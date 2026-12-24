# The geometric algebra object: a metric plus factories for its elements.

"""
    GeometricAlgebra(q = 0, r = 0)
    GeometricAlgebra(form)
    GeometricAlgebra(space)
    GeometricAlgebra(M)

A geometric (Clifford) algebra with sparse multivectors. There are two kinds:

- `GeometricAlgebra(q, r)` has an unbounded number of basis vectors, as in the C# library (up to the 128 bits of a basis
  blade): the first q square to −1, the next r to 0, and all others to +1. The cost depends only on the stored terms.
- The other forms have a fixed dimension and any symmetric metric, from a [`QuadraticForm`](@ref), a space of NuGA or a matrix.
  The basis need not be orthogonal.

Named metrics: `euclidean(GeometricAlgebra)`, `euclidean(GeometricAlgebra, n)`, `from_signature(GeometricAlgebra, p, q, r)`,
[`projective`](@ref) and [`conformal`](@ref).
"""
struct GeometricAlgebra
    form::Union{Nothing,QuadraticForm}
    counts::Tuple{Int,Int}              # q and r of an unbounded algebra
    negative::Blade                     # basis vectors with the square -1
    null::Blade                         # basis vectors with the square 0
    scaled::Vector{Pair{Int,Float64}}   # basis vectors with any other square than 1
    blade_products::Dict{Tuple{Blade,Blade},Vector{Pair{Blade,Float64}}}  # for a basis that is not orthogonal
    lock::ReentrantLock
end

function GeometricAlgebra(q::Integer = 0, r::Integer = 0)
    q >= 0 && r >= 0 || throw(ArgumentError("The counts of a signature must not be negative."))
    q + r <= MAX_BASIS_VECTORS || throw(ArgumentError("An algebra has at most $MAX_BASIS_VECTORS basis vectors."))
    return GeometricAlgebra(nothing, (q, r), (Blade(1) << q) - 1, ((Blade(1) << r) - 1) << q, [], Dict(), ReentrantLock())
end

function GeometricAlgebra(form::QuadraticForm)
    dimensions(form) <= MAX_BASIS_VECTORS || throw(ArgumentError("An algebra has at most $MAX_BASIS_VECTORS basis vectors."))
    negative, null, scaled = Blade(0), Blade(0), Pair{Int,Float64}[]
    if form.is_diagonal
        for (i, d) in enumerate(diag(form.metric))
            bit = Blade(1) << (i - 1)
            d == -1.0 ? (negative |= bit) : d == 0.0 ? (null |= bit) : d == 1.0 || push!(scaled, i => d)
        end
    end
    return GeometricAlgebra(form, (0, 0), negative, null, scaled, Dict(), ReentrantLock())
end
GeometricAlgebra(metric::AbstractMatrix{<:Real}) = GeometricAlgebra(QuadraticForm(metric))
GeometricAlgebra(space::Space) = GeometricAlgebra(QuadraticForm(metric_matrix(space)))

from_signature(::Type{GeometricAlgebra}, p::Integer, q::Integer = 0, r::Integer = 0) =
    GeometricAlgebra(from_signature(QuadraticForm, p, q, r))
euclidean(::Type{GeometricAlgebra}) = GeometricAlgebra()
euclidean(::Type{GeometricAlgebra}, n::Integer) = from_signature(GeometricAlgebra, n)

"""The unbounded algebra with `e₁² = 0` and all other squares +1."""
projective(::Type{GeometricAlgebra}) = GeometricAlgebra(0, 1)
"""The unbounded algebra with `e₁² = −1` and all other squares +1; see [`ConformalSpace`](@ref)."""
conformal(::Type{GeometricAlgebra}) = GeometricAlgebra(1, 0)

"""
    as_algebra(x)

The algebra of a [`GeometricAlgebra`](@ref) (itself), a [`QuadraticForm`](@ref) or a space.
"""
as_algebra(ga::GeometricAlgebra) = ga
as_algebra(x::Union{QuadraticForm,Space}) = GeometricAlgebra(x)

# ------------------------------------------------------------------------------------------------- properties

"""The bilinear form of an algebra of fixed dimension."""
form(ga::GeometricAlgebra) =
    ga.form === nothing ? throw(ArgumentError("This algebra has an unbounded number of basis vectors and no metric matrix.")) : ga.form

"""The number of basis vectors, or `nothing` if it is unbounded."""
dimension(ga::GeometricAlgebra) = ga.form === nothing ? nothing : dimensions(ga.form)

"""True if the metric is diagonal in the basis."""
is_orthogonal(ga::GeometricAlgebra) = ga.form === nothing || ga.form.is_diagonal

"""
    basis_count(ga, n)

The checked number of basis vectors: n, or the dimension of the algebra if n is `nothing`.
"""
function basis_count(ga::GeometricAlgebra, n::Union{Nothing,Integer})
    d = dimension(ga)
    if n === nothing
        d === nothing && throw(ArgumentError("Give the number of basis vectors, because this algebra has no fixed dimension."))
        return d
    end
    0 <= n <= something(d, MAX_BASIS_VECTORS) ||
        throw(ArgumentError("The number of basis vectors $n is not between 0 and $(something(d, MAX_BASIS_VECTORS))."))
    return Int(n)
end

function check_index(ga::GeometricAlgebra, i::Integer)
    range = 1:something(dimension(ga), MAX_BASIS_VECTORS)
    i in range || throw(BoundsError(range, i))
    return i
end

"""The square of the basis vector `e_i`."""
function square(ga::GeometricAlgebra, i::Integer)
    check_index(ga, i)
    ga.form === nothing || return ga.form.metric[i, i]
    bit = Blade(1) << (i - 1)
    return ga.negative & bit != 0 ? -1.0 : ga.null & bit != 0 ? 0.0 : 1.0
end

"""
    metric_matrix(ga, n = nothing)

The metric of the first n basis vectors.
"""
function metric_matrix(ga::GeometricAlgebra, n::Union{Nothing,Integer} = nothing)
    n = basis_count(ga, n)
    return ga.form === nothing ? diagm(Float64[square(ga, i) for i in 1:n]) : ga.form.metric[1:n, 1:n]
end

Base.:(==)(a::GeometricAlgebra, b::GeometricAlgebra) = a === b || (a.form == b.form && a.counts == b.counts)
Base.hash(ga::GeometricAlgebra, h::UInt) = hash(ga.form, hash(ga.counts, h))
Base.broadcastable(ga::GeometricAlgebra) = Ref(ga)
Base.show(io::IO, ga::GeometricAlgebra) =
    ga.form === nothing ? print(io, "GeometricAlgebra(", ga.counts[1], ", ", ga.counts[2], ")") :
    print(io, "GeometricAlgebra with signature ", Tuple(ga.form.signature))

# ------------------------------------------------------------------------------------ products of basis blades

# Product of the squares of the basis vectors of a blade, for a diagonal metric
function blade_square(ga::GeometricAlgebra, b::Blade)
    b & ga.null == 0 || return 0.0
    w = isodd(count_ones(b & ga.negative)) ? -1.0 : 1.0
    for (i, d) in ga.scaled
        (b >> (i - 1)) & 1 == 1 && (w *= d)
    end
    return w
end

# e_i ⌋ e_B for any metric
function contract_basis_vector(ga::GeometricAlgebra, i::Int, b::Blade)
    out, sign = Pair{Blade,Float64}[], 1.0
    for j in indices_of(b)
        m = ga.form.metric[i, j]
        m == 0.0 || push!(out, b ⊻ (Blade(1) << (j - 1)) => sign * m)
        sign = -sign
    end
    return out
end

# e_A e_B for any metric, by the recursion (e_i ∧ R) X = e_i (R X) − (e_i ⌋ R) X. The results are kept.
function blade_product(ga::GeometricAlgebra, a::Blade, b::Blade)
    a == 0 && return [b => 1.0]
    b == 0 && return [a => 1.0]
    return lock(ga.lock) do
        haskey(ga.blade_products, (a, b)) && return ga.blade_products[(a, b)]
        i = trailing_zeros(a) + 1
        low = Blade(1) << (i - 1)
        rest = a ⊻ low
        out = Dict{Blade,Float64}()
        add!(k, v) = (out[k] = get(out, k, 0.0) + v)
        for (k, c) in blade_product(ga, rest, b)
            k & low == 0 && add!(k | low, op_sign(low, k) * c)
            for (t, m) in contract_basis_vector(ga, i, k)
                add!(t, m * c)
            end
        end
        for (r, m) in contract_basis_vector(ga, i, rest), (t, c) in blade_product(ga, r, b)
            add!(t, -m * c)
        end
        ga.blade_products[(a, b)] = sort!([k => v for (k, v) in out if v != 0.0]; by = first)
    end
end
