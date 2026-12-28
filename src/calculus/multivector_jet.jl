# Multivectors that carry their derivatives.

"""
    MultivectorJet(truncation, coefficients)

An immutable multivector with its derivatives, stored as the coefficients of a truncated series.

A function written with the functions and operators of [`Multivector`](@ref NuGA.Algebra.Multivector) also accepts a jet, and then
returns its value together with its exact derivatives. The products follow the product rule `A∗∂(FG) = (A∗∂F)G + F(A∗∂G)`, with the
order of the factors kept. Results that are numbers are [`ScalarJet`](@ref)s.

Create one with [`multivector_variable`](@ref), [`multivector_from_directions`](@ref) or [`constant_jet`](@ref).
"""
struct MultivectorJet
    truncation::Truncation
    coefficients::Vector{Multivector}
    function MultivectorJet(t::Truncation, c::AbstractVector{Multivector})
        length(c) == length(t) || throw(DimensionMismatch("Expected $(length(t)) coefficients, got $(length(c))."))
        foreach(x -> Algebra.check_same_algebra(c[1], x), c)
        return new(t, c)
    end
end

constant_jet(t::Truncation, x::Multivector) = MultivectorJet(t, [x; fill(zero(x), length(t) - 1)])
"""`X + t·A` up to the given order in t."""
multivector_variable(x::Multivector, a::Multivector; order::Integer = 1) =
    MultivectorJet(taylor_truncation(order), [x; a; fill(zero(x), max(order - 1, 0))][1:order+1])
"""`X + Σ t_i·directions[i]` to first order."""
multivector_from_directions(x::Multivector, directions::AbstractVector{Multivector}) =
    MultivectorJet(direction_truncation(length(directions)), [x; directions])

const AnyJet = Union{ScalarJet,MultivectorJet}

value(x::MultivectorJet) = x.coefficients[1]
value(x::Multivector) = x
algebra(x::MultivectorJet) = algebra(value(x))
derivative(x::MultivectorJet, k::Integer = 1) = (f = x.truncation.factors[k+1]; f == 1.0 ? x.coefficients[k+1] : x.coefficients[k+1] * f)
Base.getindex(x::MultivectorJet, i::AbstractVector{<:Integer}) = ScalarJet(x.truncation, [c[i] for c in x.coefficients])
Base.getindex(x::MultivectorJet, i::Integer...) = x[collect(Int, i)]
function inner_derivative(x::MultivectorJet, k::Integer = 1)
    t = x.truncation
    f, c = t.inner.factors[k+1], x.coefficients[k+1:length(t.inner):end]
    return MultivectorJet(t.outer, f == 1.0 ? c : c .* f)
end
is_k_vector(x::MultivectorJet, k::Integer) = all(c -> is_k_vector(c, k), x.coefficients)
span_dimension(x::MultivectorJet) = maximum(span_dimension, x.coefficients)
scalar_part(x::MultivectorJet) = ScalarJet(x.truncation, scalar_part.(x.coefficients))
Base.broadcastable(x::MultivectorJet) = Ref(x)
Base.:(==)(x::MultivectorJet, y::MultivectorJet) = x.truncation == y.truncation && x.coefficients == y.coefficients
Base.hash(x::MultivectorJet, h::UInt) = hash(x.coefficients, hash(x.truncation, h))
Base.show(io::IO, x::MultivectorJet) = print(io, "MultivectorJet(", x.truncation, ", ", join(x.coefficients, ", "), ")")

new_jet(x::MultivectorJet, c) = MultivectorJet(x.truncation, c)
new_jet(::MultivectorJet, t::Truncation, c) = MultivectorJet(t, c)
with_value(x::MultivectorJet, v::Multivector) = new_jet(x, [v; @view x.coefficients[2:end]])
lift(x::MultivectorJet, v::Multivector) = constant_jet(x.truncation, v)
lift(x::MultivectorJet, v::Real) = lift(x, scalar(algebra(x), v))
lift(x::MultivectorJet, v::ScalarJet) = scalar_to_multivector(algebra(x), v)
"""The jet of a number as a multivector of grade 0."""
scalar_to_multivector(ga, x::ScalarJet) = MultivectorJet(x.truncation, [scalar(as_algebra(ga), c) for c in x.coefficients])

# ------------------------------------------------------------------------------------------------------- linear maps

"""
    map_linear(f, jet)

The image under a fixed **linear** map, such as a [`LinearMap`](@ref NuGA.Algebra.LinearMap). The map is applied to every coefficient, so the result is
wrong for a function that is not linear.
"""
map_linear(f, x::MultivectorJet) = new_jet(x, Multivector[f(c) for c in x.coefficients])
(f::AbstractLinearMap)(x::MultivectorJet) = map_linear(f, x)
grade(x::MultivectorJet, k::Integer) = map_linear(c -> grade(c, k), x)
Base.reverse(x::MultivectorJet) = map_linear(reverse, x)
Base.:~(x::MultivectorJet) = reverse(x)
Base.:-(x::MultivectorJet) = map_linear(-, x)
Base.:+(x::MultivectorJet) = x
for f in (:even_part, :odd_part, :grade_involution, :clifford_conjugate)
    @eval $f(x::MultivectorJet) = map_linear($f, x)
end
for f in (:dual, :undual, :edual, :eundual)
    @eval $f(x::MultivectorJet, n::Union{Nothing,Integer} = nothing) = map_linear(c -> $f(c, n), x)
end

# ---------------------------------------------------------------------------------------------------------- products

"""
    bilinear(product, X, Y)

Any product of jets that is linear in both factors, by the product rule.
"""
function bilinear(product, x::MultivectorJet, y::MultivectorJet)
    x, y = align(x, y)
    a, b = x.coefficients, y.coefficients
    zero_value = zero(a[1])
    return new_jet(x, Multivector[
        foldl(+, (product(a[i], b[j]) for (i, j) in pairs if !is_zero(a[i]) && !is_zero(b[j])); init = zero_value) for
        pairs in x.truncation.pairs
    ])
end
function scalar_bilinear(product, x::MultivectorJet, y::MultivectorJet)
    x, y = align(x, y)
    return ScalarJet(x.truncation, [sum(product(x.coefficients[i], y.coefficients[j]) for (i, j) in pairs) for pairs in x.truncation.pairs])
end
for (f, combine) in ((:gp, :bilinear), (:op, :bilinear), (:lcp, :bilinear), (:rcp, :bilinear), (:fdp, :bilinear), (:hip, :bilinear),
    (:cp, :bilinear), (:acp, :bilinear), (:egp, :bilinear), (:elcp, :bilinear), (:ercp, :bilinear), (:efdp, :bilinear),
    (:ehip, :bilinear), (:ecp, :bilinear), (:eacp, :bilinear), (:sp, :scalar_bilinear), (:esp, :scalar_bilinear))
    @eval $f(x::MultivectorJet, y::MultivectorJet) = $combine($f, x, y)
    @eval $f(x::MultivectorJet, y::Union{Multivector,Real,ScalarJet}) = $f(x, lift(x, y))
    @eval $f(x::Union{Multivector,Real,ScalarJet}, y::MultivectorJet) = $f(lift(y, x), y)
end
Base.:*(x::MultivectorJet, y::MultivectorJet) = gp(x, y)
Base.:*(x::MultivectorJet, y::Union{Multivector,ScalarJet}) = gp(x, y)
Base.:*(x::Union{Multivector,ScalarJet}, y::MultivectorJet) = gp(x, y)
Base.:*(x::MultivectorJet, y::Real) = map_linear(c -> c * y, x)
Base.:*(x::Real, y::MultivectorJet) = y * x
Base.:*(x::ScalarJet, y::Multivector) = MultivectorJet(x.truncation, [y * c for c in x.coefficients])
Base.:*(x::Multivector, y::ScalarJet) = y * x
Base.:/(x::MultivectorJet, y::Real) = map_linear(c -> c / y, x)
Base.:/(x::MultivectorJet, y::ScalarJet) = with_value(gp(x, 1.0 / y), value(x) / value(y))
Base.:/(x::Multivector, y::ScalarJet) = constant_jet(y.truncation, x) / y
const JetFactor = Union{MultivectorJet,Multivector,ScalarJet,Real}
for (operator, f) in ((:∧, :op), (:(Base.:|), :lcp))
    @eval $operator(x::MultivectorJet, y::MultivectorJet) = $f(x, y)
    @eval $operator(x::MultivectorJet, y::Union{Multivector,ScalarJet,Real}) = $f(x, y)
    @eval $operator(x::Union{Multivector,ScalarJet,Real}, y::MultivectorJet) = $f(x, y)
end
for operator in (:+, :-)
    @eval Base.$operator(x::MultivectorJet, y::MultivectorJet) = ((x, y) = align(x, y); new_jet(x, map($operator, x.coefficients, y.coefficients)))
    @eval Base.$operator(x::MultivectorJet, y::Union{Multivector,ScalarJet,Real}) = $operator(x, lift(x, y))
    @eval Base.$operator(x::Union{Multivector,ScalarJet,Real}, y::MultivectorJet) = $operator(lift(y, x), y)
    @eval Base.$operator(x::Multivector, y::ScalarJet) = $operator(constant_jet(y.truncation, x), y)
    @eval Base.$operator(x::ScalarJet, y::Multivector) = $operator(x, constant_jet(x.truncation, y))
end
scalar_product(x::MultivectorJet, y::MultivectorJet) = sp(x, y)
commutator(x::MultivectorJet, y::MultivectorJet) = cp(x, y)
anti_commutator(x::MultivectorJet, y::MultivectorJet) = acp(x, y)

# --------------------------------------------------------------------------------------------------- norms and powers

norm_squared(x::MultivectorJet) = sp(x, reverse(x))
# A null multivector has a norm without a derivative, which is an error.
LinearAlgebra.norm(x::MultivectorJet) = sqrt(abs(norm_squared(x)))
enorm_squared(x::MultivectorJet) = esp(x, reverse(x))
enorm(x::MultivectorJet) = sqrt(enorm_squared(x))
LinearAlgebra.normalize(x::MultivectorJet) = x / norm(x)
enormalized(x::MultivectorJet) = x / enorm(x)
# This is the inverse only while X stays a versor or a blade; use inv if the derivatives point out of the set of versors.
versor_inverse(x::MultivectorJet) = reverse(x) / norm_squared(x)
hermitian_inverse(x::MultivectorJet) = reverse(x) / enorm_squared(x)
# The derivatives of the inverse Y follow from (XY)' = 0.
function Base.inv(x::MultivectorJet)
    a, y = x.coefficients, Multivector[inv(value(x))]
    for pairs in x.truncation.pairs[2:end]
        total = foldl(+, (gp(a[i], y[j]) for (i, j) in pairs if i != 1 && !is_zero(a[i])); init = zero(a[1]))
        push!(y, -gp(y[1], total))
    end
    return new_jet(x, y)
end
get_inverse(x::MultivectorJet) = inv(x)
function Base.:^(x::MultivectorJet, n::Integer)
    n < 0 && return inv(x)^-n
    return n == 0 ? lift(x, 1.0) : Base.power_by_squaring(x, n)
end
Base.copy(x::MultivectorJet) = x

# --------------------------------------------------------------------------------------------------------- functions

# The derivatives are right for arguments that do not commute with their derivatives.
function Base.exp(x::MultivectorJet)
    s = scalar_part(x)
    y = x - s
    m = enorm(value(y))
    isfinite(m) || throw(ArgumentError("The exponential needs finite coefficients."))
    halvings = m > 0.5 ? max(0, ceil(Int, log2(2m))) : 0
    r = jet_series(y * ldexp(1.0, -halvings), 0, 1, n -> 1.0 / n)
    for _ in 1:halvings
        r = gp(r, r)
    end
    return with_value(r * exp(s), exp(value(x)))
end
function jet_series(x::MultivectorJet, first::Int, step::Int, ratio)
    base = step == 1 ? x : gp(x, x)
    power = first == 0 ? lift(x, 1.0) : x
    c, total = 1.0, power
    for n in 1:300
        c *= ratio(n)
        power = gp(base, power)
        term = power * c
        total += term
        all(enorm(t) <= 1e-3eps() * enorm(s) for (t, s) in zip(term.coefficients, total.coefficients)) && return total
    end
    throw(ArgumentError("The power series did not converge."))
end
Base.sin(x::MultivectorJet) = jet_series(x, 1, 2, n -> -1.0 / (2n * (2n + 1)))
Base.cos(x::MultivectorJet) = jet_series(x, 0, 2, n -> -1.0 / ((2n - 1) * 2n))
Base.sinh(x::MultivectorJet) = jet_series(x, 1, 2, n -> 1.0 / (2n * (2n + 1)))
Base.cosh(x::MultivectorJet) = jet_series(x, 0, 2, n -> 1.0 / ((2n - 1) * 2n))

"""
    versor_map(V, X)

`V X̂ V⁻¹` (`V X V⁻¹` for an even V), where the versor, the multivector or both may be jets.
"""
function versor_map(versor::Union{Multivector,MultivectorJet}, x::Union{Multivector,MultivectorJet})
    is_even(value(versor)) || is_odd(value(versor)) || throw(ArgumentError("A versor is even or odd."))
    is_odd(value(versor)) && (x = grade_involution(x))
    return versor * x * versor_inverse(versor)
end

"""
    outermorphism_of(images, X)

The outermorphism that maps the basis vector i to `images[i]`, applied to X. The images, X or both may be jets, so this differentiates with
respect to the linear map as well. The images may belong to another algebra than X.
"""
function outermorphism_of(images::AbstractVector, x::Union{Multivector,MultivectorJet})
    cache = Dict{Blade,Any}()
    function image(b::Blade)
        get!(cache, b) do
            i = Algebra.blade_bits(b)
            rest = b ⊻ (Blade(1) << (i - 1))
            rest == 0 ? images[i] : image(rest) ∧ images[i]
        end
    end
    parts = x isa MultivectorJet ? x.coefficients : [x]
    blades = sort!(unique(reduce(vcat, (c.blades for c in parts); init = Blade[])))
    all(b -> Algebra.blade_bits(b) <= length(images), blades) || throw(ArgumentError("X uses basis vectors without an image."))
    total = zero(value(isempty(images) ? x : images[1]))
    for b in blades
        c = x[indices_of(b)]
        total = total + (b != 0 ? image(b) * c : c isa ScalarJet ? scalar_to_multivector(algebra(total), c) : c)
    end
    return total
end

const AnyMultivector = Union{Multivector,MultivectorJet}

# For each value the jet value + Σ t_k·term for the pairs k => term in terms, with the coefficients k of a truncation. The values and the terms may
# carry derivatives already. The results then have a product of truncations, whose inner series has the new derivatives. `outer` is a truncation that
# the results must begin with.
function nested_jets(t::Truncation, values, terms, outer::Union{Nothing,Truncation})
    for x in Iterators.flatten((values, (last(p) for d in terms for p in d)))
        x isa MultivectorJet && (outer = outer === nothing ? x.truncation : common_truncation(outer, x.truncation))
    end
    whole = outer === nothing ? t : product_truncation(outer, t)
    return map(collect(zip(values, terms))) do (x, d)
        c = fill(zero(value(x)), length(whole))
        for (k, v) in Iterators.flatten(((0 => x,), d))
            v isa MultivectorJet ? (c[k+1:length(t):end] = embed(v, outer).coefficients) : (c[k+1] = v)
        end
        MultivectorJet(whole, c)
    end
end
