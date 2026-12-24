# Sparse multivectors.

const MAX_DENSE = 20    # largest number of basis vectors for arrays of all coefficients
const MAX_MATRIX = 12   # largest number of basis vectors for matrices that act on such arrays

"""
    Multivector

An immutable element of a [`GeometricAlgebra`](@ref): the basis blades with a non-zero coefficient, sorted by their bit masks.
Create one with [`multivector`](@ref), [`scalar`](@ref), [`vector`](@ref), [`blade_term`](@ref), [`bivector`](@ref) or
[`pseudoscalar`](@ref).

| Operator | Meaning | Function |
|:---------|:--------|:---------|
| `X * Y` | geometric product | [`gp`](@ref) |
| `X ∧ Y` | outer product | [`op`](@ref) |
| `X \\| Y` | left contraction | [`lcp`](@ref) |
| `~X` | reverse | `reverse(X)` |
| `X ^ n` | integer power, also negative | |
| `X[1, 3]` | coefficient of `e₁ ∧ e₃`; `X[]` is the scalar part | |

`+`, `-`, `*` and `/` also take real numbers. `exp`, `sin`, `cos`, `sinh`, `cosh`, `inv`, `norm`, `normalize`, `==` and `≈` are
defined. Iteration gives `(indices, coefficient)` pairs by grade.
"""
struct Multivector
    algebra::GeometricAlgebra
    blades::Vector{Blade}
    coefficients::Vector{Float64}
end

# From sorted distinct blades; drops exact zeros
function from_sorted(ga::GeometricAlgebra, blades::Vector{Blade}, c::Vector{Float64})
    any(iszero, c) || return Multivector(ga, blades, c)
    keep = findall(!iszero, c)
    return Multivector(ga, blades[keep], c[keep])
end
function from_dict(ga::GeometricAlgebra, terms::Dict{Blade,Float64})
    blades = sort!([k for (k, v) in terms if v != 0.0])
    return Multivector(ga, blades, Float64[terms[k] for k in blades])
end
from_dense(ga::GeometricAlgebra, c::Vector{Float64}) = (k = findall(!iszero, c); Multivector(ga, Blade.(k .- 1), c[k]))

# ---------------------------------------------------------------------------------------------------- factories

"""
    multivector(ga, terms)

A multivector from pairs `indices => coefficient` such as `[[1, 2] => 3.0, [] => 1.0]` (a list or a `Dict`), or from an array of
all `2ⁿ` coefficients. In the array, the blade with the bit mask b is at the position `b + 1`: 1, e1, e2, e12, e3, …
An integer key is a bit mask. `ga` can also be a form or a space.
"""
function multivector(ga, terms)
    ga = as_algebra(ga)
    out = Dict{Blade,Float64}()
    for (key, c) in terms
        c == 0 && continue
        sign, b = key isa Integer ? (1, check_mask(key)) : blade_of(key)
        b == 0 || check_index(ga, blade_bits(b))
        sign == 0 || (out[b] = get(out, b, 0.0) + sign * Float64(c))
    end
    return from_dict(ga, out)
end
function multivector(ga, coefficients::AbstractVector{<:Real})
    ga, c = as_algebra(ga), Vector{Float64}(coefficients)
    ispow2(length(c)) || throw(DimensionMismatch("Expected 2ⁿ coefficients, not $(length(c))."))
    d = dimension(ga)
    d === nothing || length(c) == 1 << d || throw(DimensionMismatch("Expected $(1 << d) coefficients, not $(length(c))."))
    return from_dense(ga, c)
end
check_mask(b::Integer) = b >= 0 ? Blade(b) : throw(ArgumentError("The bit mask of a basis blade must not be negative."))
blade_bits(b::Blade) = MAX_BASIS_VECTORS - leading_zeros(b)

"""The multivector 0 of an algebra."""
zero_multivector(ga) = Multivector(as_algebra(ga), Blade[], Float64[])

scalar(ga::GeometricAlgebra, x::Real = 1.0) = from_sorted(ga, Blade[0], [Float64(x)])

"""
    vector(ga, x₁, x₂, …)
    vector(ga, x)

The vector with the given coordinates; missing ones are zero.
"""
vector(ga::GeometricAlgebra, x::Real...) = vector(ga, collect(Float64, x))
function vector(ga::GeometricAlgebra, x::Union{AbstractVector{<:Real},Tuple})
    v = as_vector(x)
    isempty(v) || check_index(ga, length(v))
    return from_sorted(ga, [Blade(1) << i for i in 0:length(v)-1], copy(v))
end

"""The columns of a matrix as a list of vectors."""
vectors(ga, m::AbstractMatrix{<:Real}) = [vector(as_algebra(ga), c) for c in eachcol(m)]

"""
    blade_term(ga, indices, x = 1)

`x e_{i₁} ∧ e_{i₂} ∧ …` for basis vectors in the given order. An integer stands for one basis vector.
"""
function blade_term(ga, indices, x::Real = 1.0)
    ga = as_algebra(ga)
    foreach(i -> check_index(ga, i), indices)
    sign, b = blade_of(indices)
    return from_sorted(ga, [b], [sign * Float64(x)])
end

"""
    bivector(ga, C)

`Σ_{i<j} C[i, j] eᵢ ∧ eⱼ` for a skew-symmetric matrix C.
"""
function bivector(ga::GeometricAlgebra, c::AbstractMatrix{<:Real})
    n = size(c, 1)
    size(c, 2) == n || throw(DimensionMismatch("A bivector needs a square matrix."))
    all(isfinite, c) && maximum(abs, c + c'; init = 0.0) <= 1e-12max(1.0, NuGA.max_abs(c)) ||
        throw(ArgumentError("The matrix is not skew-symmetric."))
    n == 0 || check_index(ga, n)
    return from_dict(ga, Dict{Blade,Float64}(Blade(1) << (i - 1) | Blade(1) << (j - 1) => 0.5 * (c[i, j] - c[j, i]) for j in 2:n for i in 1:j-1))
end

"""
    pseudoscalar(ga, n = nothing)

`e₁ ∧ … ∧ e_n`; n is needed for an algebra without a fixed dimension.
"""
function pseudoscalar(ga::GeometricAlgebra, n::Union{Nothing,Integer} = nothing)
    n = basis_count(ga, n)
    return Multivector(ga, [n == 128 ? typemax(Blade) : (Blade(1) << n) - 1], [1.0])
end
"""The inverse of the pseudoscalar. It does not exist for a degenerate metric."""
function pseudoscalar_inverse(ga::GeometricAlgebra, n::Union{Nothing,Integer} = nothing)
    # The determinant of a singular metric that is not diagonal is only zero up to rounding errors.
    ga.form !== nothing && basis_count(ga, n) == dimension(ga) && is_degenerate(ga.form) &&
        throw(GeometryError("The pseudoscalar of a degenerate metric has no inverse."))
    return versor_inverse(pseudoscalar(ga, n))
end

"""The outer product of a list of multivectors, 1 for an empty list."""
outer_product(ga::GeometricAlgebra, factors) = foldl(op, factors; init = scalar(ga))
"""The geometric product of a list of multivectors, 1 for an empty list."""
geometric_product(ga::GeometricAlgebra, factors) = foldl(gp, factors; init = scalar(ga))

random_coefficients(rng::AbstractRNG, n::Integer) = 2.0 .* rand(rng, n) .- 1.0
"""
    random_vector(ga, [rng,] n = nothing)

A vector with coordinates that are uniform on [−1, 1).
"""
random_vector(ga::GeometricAlgebra, rng::AbstractRNG = default_rng(), n::Union{Nothing,Integer} = nothing) =
    vector(ga, random_coefficients(rng, basis_count(ga, n)))
"""
    random_k_vector(ga, [rng,] k, n = nothing)

All coefficients of grade k uniform on [−1, 1). This is not a blade in general.
"""
function random_k_vector(ga::GeometricAlgebra, rng::AbstractRNG, k::Integer, n::Union{Nothing,Integer} = nothing)
    indices = NuGA.combinations(basis_count(ga, n), k)
    return multivector(ga, indices .=> random_coefficients(rng, length(indices)))
end
random_k_vector(ga::GeometricAlgebra, k::Integer, n::Union{Nothing,Integer} = nothing) = random_k_vector(ga, default_rng(), k, n)
"""
    random_blade(ga, [rng,] k, n = nothing)

The outer product of k random vectors.
"""
random_blade(ga::GeometricAlgebra, rng::AbstractRNG, k::Integer, n::Union{Nothing,Integer} = nothing) =
    outer_product(ga, [random_vector(ga, rng, n) for _ in 1:k])
random_blade(ga::GeometricAlgebra, k::Integer, n::Union{Nothing,Integer} = nothing) = random_blade(ga, default_rng(), k, n)
"""
    random_multivector(ga, [rng,] n = nothing)

All coefficients of all grades uniform on [−1, 1).
"""
random_multivector(ga::GeometricAlgebra, rng::AbstractRNG = default_rng(), n::Union{Nothing,Integer} = nothing) =
    from_dense(ga, random_coefficients(rng, 1 << basis_count(ga, n)))

# --------------------------------------------------------------------------------------------------- properties

"""The [`GeometricAlgebra`](@ref) of a multivector or a map."""
algebra(x::Multivector) = x.algebra
"""The stored terms as pairs of a bit mask and a coefficient, sorted by the mask."""
terms(x::Multivector) = x.blades .=> x.coefficients
"""The number of stored terms."""
Base.length(x::Multivector) = length(x.blades)
Base.eltype(::Type{Multivector}) = Tuple{Vector{Int},Float64}
function Base.iterate(x::Multivector, state = (sortperm(x.blades; by = b -> (count_ones(b), b)), 1))
    order, i = state
    i > length(order) && return nothing
    return (indices_of(x.blades[order[i]]), x.coefficients[order[i]]), (order, i + 1)
end
Base.broadcastable(x::Multivector) = Ref(x)

function coefficient(x::Multivector, b::Blade)
    i = searchsortedfirst(x.blades, b)
    return i <= length(x.blades) && x.blades[i] == b ? x.coefficients[i] : 0.0
end
Base.getindex(x::Multivector, indices::Integer...) = x[collect(Int, indices)]
function Base.getindex(x::Multivector, indices::AbstractVector{<:Integer})
    sign, b = blade_of(indices)
    return sign == 0 ? 0.0 : sign * coefficient(x, b)
end

is_zero(x::Multivector) = isempty(x.blades)
Base.iszero(x::Multivector) = is_zero(x)
Base.zero(x::Multivector) = zero_multivector(x.algebra)
Base.one(x::Multivector) = scalar(x.algebra)
"""The largest index of a basis vector in use."""
span_dimension(x::Multivector) = is_zero(x) ? 0 : blade_bits(x.blades[end])
"""The coefficient of grade 0."""
scalar_part(x::Multivector) = is_zero(x) || x.blades[1] != 0 ? 0.0 : x.coefficients[1]
"""
    grades(X, tolerance = 0)

The grades that have a coefficient above the tolerance in magnitude, in ascending order.
"""
grades(x::Multivector, tolerance::Real = 0.0) = sort!(unique(count_ones(b) for (b, c) in terms(x) if abs(c) > tolerance))
"""
    is_k_vector(X, k = nothing)

True if all terms have the same grade, or the grade k. Zero has every grade.
"""
is_k_vector(x::Multivector) = allequal(count_ones(b) for b in x.blades)
is_k_vector(x::Multivector, k::Integer) = all(b -> count_ones(b) == k, x.blades)
"""True if all grades are even."""
is_even(x::Multivector) = all(b -> iseven(count_ones(b)), x.blades)
"""True if all grades are odd."""
is_odd(x::Multivector) = all(b -> isodd(count_ones(b)), x.blades)

# The number of basis vectors for arrays: n, the dimension of the algebra or the number in use
function dense_size(x::Multivector, n::Union{Nothing,Integer})
    n = something(n, dimension(x.algebra), span_dimension(x))
    n >= span_dimension(x) || throw(DimensionMismatch("The multivector uses the basis vector $(span_dimension(x)), so n = $n is too small."))
    return Int(n)
end

# -------------------------------------------------------------------------------------------------- conversions

"""
    to_array(X, n = nothing)

All `2ⁿ` coefficients, with the blade of the bit mask b at the position `b + 1`.
"""
function to_array(x::Multivector, n::Union{Nothing,Integer} = nothing)
    n = dense_size(x, n)
    n <= MAX_DENSE || throw(ArgumentError("An array of 2^$n coefficients is too large."))
    c = zeros(1 << n)
    for (b, v) in terms(x)
        c[Int(b)+1] = v
    end
    return c
end

"""
    to_vector(X, n = nothing)

The coordinates of the grade-1 part.
"""
function to_vector(x::Multivector, n::Union{Nothing,Integer} = nothing)
    v = zeros(dense_size(x, n))
    for (b, c) in terms(x)
        count_ones(b) == 1 && (v[blade_bits(b)] = c)
    end
    return v
end

"""
    to_skew_matrix(X, n = nothing)

The skew-symmetric matrix C of the grade-2 part `Σ_{i<j} C[i, j] eᵢ ∧ eⱼ`, as in [`coefficients_matrix`](@ref).
"""
function to_skew_matrix(x::Multivector, n::Union{Nothing,Integer} = nothing)
    n = dense_size(x, n)
    c = zeros(n, n)
    for (b, v) in terms(x)
        count_ones(b) == 2 || continue
        i, j = indices_of(b)
        c[i, j], c[j, i] = v, -v
    end
    return c
end

"""
    in_algebra(X, ga)

The same coefficients on the basis blades of another algebra.
"""
function in_algebra(x::Multivector, ga)
    ga = as_algebra(ga)
    is_zero(x) || span_dimension(x) == 0 || check_index(ga, span_dimension(x))
    return Multivector(ga, x.blades, x.coefficients)
end

# ----------------------------------------------------------------------------------------------- parts of terms

select(x::Multivector, keep) = Multivector(x.algebra, x.blades[keep], x.coefficients[keep])
"""
    grade(X, k)

The part of grade k.
"""
grade(x::Multivector, k::Integer) = select(x, count_ones.(x.blades) .== k)
"""
    part(X, predicate)

The terms for which `predicate(indices, coefficient)` is true.
"""
part(x::Multivector, predicate) = select(x, Bool[predicate(indices_of(b), c) for (b, c) in terms(x)])
"""The terms of even grade."""
even_part(x::Multivector) = select(x, iseven.(count_ones.(x.blades)))
"""The terms of odd grade."""
odd_part(x::Multivector) = select(x, isodd.(count_ones.(x.blades)))
"""The terms with a coefficient above an absolute tolerance."""
drop_small_terms(x::Multivector, tolerance::Real = 1e-12) = select(x, abs.(x.coefficients) .> tolerance)
"""
    map_coefficients(f, X)

Every stored coefficient c replaced by `f(c)`.
"""
map_coefficients(f, x::Multivector) = from_sorted(x.algebra, x.blades, Float64[f(c) for c in x.coefficients])

# -------------------------------------------------------------------------------------------------- involutions

signed(x::Multivector, sign) = Multivector(x.algebra, x.blades, sign.(count_ones.(x.blades)) .* x.coefficients)
"""
    reverse(X)
    ~X

The order of the vector factors reversed: grade k is multiplied by `(−1)^(k(k−1)/2)`.
"""
Base.reverse(x::Multivector) = signed(x, reverse_sign)
Base.:~(x::Multivector) = reverse(x)
"""Grade k multiplied by `(−1)^k`."""
grade_involution(x::Multivector) = signed(x, grade_involution_sign)
"""Grade k multiplied by `(−1)^(k(k+1)/2)`."""
clifford_conjugate(x::Multivector) = signed(x, clifford_conjugate_sign)

# -------------------------------------------------------------------------------------------------------- norms

"""
    norm_squared(X)

The scalar part of `X ~X` in the metric. It can be negative, or zero for an X that is not zero.
"""
norm_squared(x::Multivector) = sp(x, reverse(x))
LinearAlgebra.norm(x::Multivector) = sqrt(abs(norm_squared(x)))
"""The sum of the squared coefficients, whatever the metric."""
enorm_squared(x::Multivector) = dot2(x.coefficients, x.coefficients)
"""The Euclidean norm of the coefficients."""
enorm(x::Multivector) = norm(x.coefficients)
function LinearAlgebra.normalize(x::Multivector)
    n = norm(x)
    n > 0.0 || throw(GeometryError("A null multivector has no normalized form."))
    return x / n
end
"""The multivector divided by its [`enorm`](@ref)."""
function enormalized(x::Multivector)
    n = enorm(x)
    n > 0.0 || throw(GeometryError("The zero multivector has no normalized form."))
    return x / n
end

# ----------------------------------------------------------------------------------------------------- products

# The product `kind` of two multivectors. With `metric = false` all basis vectors square to +1. `commuting` keeps only the
# pairs of basis blades that commute (true) or anticommute (false), which gives the anticommutator and the commutator
# without cancellation.
function product(kind::Val, x::Multivector, y::Multivector, metric::Bool = true, commuting::Union{Nothing,Bool} = nothing)
    check_same_algebra(x, y)
    ga = x.algebra
    (is_zero(x) || is_zero(y)) && return zero_multivector(ga)
    metric &= !(kind isa Val{:op})  # the outer product does not depend on the metric
    bits = max(span_dimension(x), span_dimension(y))
    # Many terms are added up in an array of all blades, few of them in a dictionary.
    if bits <= 16 && length(x) * length(y) >= 1 << max(bits - 4, 0)
        out = zeros(1 << bits)
        add_products!((k, v) -> (@inbounds out[(k%Int)+1] += v), kind, x, y, metric, commuting)
        return from_dense(ga, out)
    end
    sums = Dict{Blade,Float64}()
    add_products!((k, v) -> (sums[k] = get(sums, k, 0.0) + v), kind, x, y, metric, commuting)
    return from_dict(ga, sums)
end

function add_products!(add!::F, kind::Val, x, y, metric, commuting) where {F}
    ga = x.algebra
    metric && !is_orthogonal(ga) && return add_general_products!(add!, kind, x, y)
    has_metric = metric && (ga.negative | ga.null != 0 || !isempty(ga.scaled))
    @inbounds for i in eachindex(x.blades)
        a, va = x.blades[i], x.coefficients[i]
        mask, grade_a = swap_parity_mask(a), count_ones(a)
        for j in eachindex(y.blades)
            b = y.blades[j]
            is_product_term(kind, a, b) || continue
            common = a & b
            if commuting !== nothing
                commuting == isodd(grade_a * count_ones(b) - count_ones(common)) && continue
            end
            v = va * y.coefficients[j]
            isodd(count_ones(mask & b)) && (v = -v)
            if has_metric
                common & ga.null == 0 || continue
                v *= blade_square(ga, common)
            end
            add!(a ⊻ b, v)
        end
    end
end

function add_general_products!(add!::F, kind::Val, x, y) where {F}
    for (a, va) in terms(x), (b, vb) in terms(y)
        k = kind isa Val{:gp} ? -2 : product_grade(kind, count_ones(a), count_ones(b))
        k == -1 && continue
        for (t, c) in blade_product(x.algebra, a, b)
            (k == -2 || count_ones(t) == k) && add!(t, va * vb * c)
        end
    end
end

# The scalar product needs only equal blades. It is summed with error compensation.
function scalar_product_value(x::Multivector, y::Multivector, metric::Bool)
    check_same_algebra(x, y)
    metric && !is_orthogonal(x.algebra) && return scalar_part(product(Val(:sp), x, y))
    left, right = Float64[], Float64[]
    for (b, c) in terms(length(x) <= length(y) ? x : y)
        push!(left, c * reverse_sign(count_ones(b)) * (metric ? blade_square(x.algebra, b) : 1.0))
        push!(right, coefficient(length(x) <= length(y) ? y : x, b))
    end
    return isempty(left) ? 0.0 : dot2(left, right)
end

check_same_algebra(x::Multivector, y::Multivector) =
    x.algebra == y.algebra || throw(ArgumentError("The multivectors belong to different algebras."))

# Each product also takes a real number for one of the multivectors.
for (name, kind, text) in (
    (:gp, :gp, "Geometric product `X Y`, also `X * Y`."),
    (:op, :op, "Outer product `X ∧ Y`."),
    (:lcp, :lcp, "Left contraction `X ⌋ Y = Σ ⟨X_r Y_s⟩_{s−r}`, also `X | Y`."),
    (:rcp, :rcp, "Right contraction `X ⌊ Y = Σ ⟨X_r Y_s⟩_{r−s}`."),
    (:fdp, :fdp, "Fat-dot product `Σ ⟨X_r Y_s⟩_{|r−s|}`."),
    (:hip, :hip, "Hestenes inner product: the fat-dot product without the scalar parts."),
)
    euclidean_name = Symbol(:e, name)
    @eval begin
        """
            $($(string(name)))(X, Y)

        $($text)
        """
        $name(x::Multivector, y::Multivector) = product(Val($(QuoteNode(kind))), x, y)
        $name(x::Multivector, y::Real) = $name(x, scalar(x.algebra, y))
        $name(x::Real, y::Multivector) = $name(scalar(y.algebra, x), y)
    end
    kind === :op && continue
    @eval begin
        """
            $($(string(euclidean_name)))(X, Y)

        The product [`$($(string(name)))`](@ref) with all basis vectors orthonormal, whatever the metric of the algebra.
        """
        $euclidean_name(x::Multivector, y::Multivector) = product(Val($(QuoteNode(kind))), x, y, false)
    end
end

"""Scalar product `X ∗ Y = ⟨X Y⟩₀`, a number."""
sp(x::Multivector, y::Multivector) = scalar_product_value(x, y, true)
"""The scalar product [`sp`](@ref) with all basis vectors orthonormal."""
esp(x::Multivector, y::Multivector) = scalar_product_value(x, y, false)

"""Commutator product `(X Y − Y X) / 2`."""
cp(x::Multivector, y::Multivector) =
    is_orthogonal(x.algebra) ? product(Val(:gp), x, y, true, false) : (gp(x, y) - gp(y, x)) * 0.5
"""Anticommutator product `(X Y + Y X) / 2`."""
acp(x::Multivector, y::Multivector) =
    is_orthogonal(x.algebra) ? product(Val(:gp), x, y, true, true) : (gp(x, y) + gp(y, x)) * 0.5
"""The commutator product [`cp`](@ref) with all basis vectors orthonormal."""
ecp(x::Multivector, y::Multivector) = product(Val(:gp), x, y, false, false)
"""The anticommutator product [`acp`](@ref) with all basis vectors orthonormal."""
eacp(x::Multivector, y::Multivector) = product(Val(:gp), x, y, false, true)

# The long names of the products
geometric_product(x::Multivector, y::Multivector) = gp(x, y)
outer_product(x::Multivector, y::Multivector) = op(x, y)
left_contraction(x::Multivector, y::Multivector) = lcp(x, y)
right_contraction(x::Multivector, y::Multivector) = rcp(x, y)
commutator(x::Multivector, y::Multivector) = cp(x, y)
"""The long name of [`sp`](@ref)."""
scalar_product(x::Multivector, y::Multivector) = sp(x, y)
"""The long name of [`acp`](@ref)."""
anti_commutator(x::Multivector, y::Multivector) = acp(x, y)

# ------------------------------------------------------------------------------------- inverses, powers and duals

"""
    versor_inverse(X)

`~X / (X ~X)` for a versor or a blade. Only the scalar part of `X ~X` is looked at.
"""
function versor_inverse(x::Multivector)
    s = norm_squared(x)
    s != 0.0 && isfinite(1.0 / s) || throw(GeometryError("A null multivector has no inverse."))
    return reverse(x) / s
end

"""
    hermitian_inverse(X)

`~X / |X|²` with the Euclidean norm of the coefficients. For a versor or a blade of a Euclidean metric this is the inverse. In
other metrics it is a pseudo-inverse that exists for every X except zero.
"""
function hermitian_inverse(x::Multivector)
    s = enorm_squared(x)
    s == 0.0 && throw(GeometryError("The zero multivector has no inverse."))
    return reverse(x) / s
end

"""
    inverse_by_matrix(X)

The inverse of any invertible multivector, from the linear system `X Y = 1`. Only the basis vectors in use enter the system, up
to $MAX_MATRIX of them.
"""
function inverse_by_matrix(x::Multivector)
    is_zero(x) && throw(GeometryError("The zero multivector has no inverse."))
    used = indices_of(reduce(|, x.blades))
    length(used) <= MAX_MATRIX || throw(ArgumentError("The multivector uses more than $MAX_MATRIX basis vectors."))
    # All blades of the basis vectors in use, in the order of the bit masks
    blades = [reduce(|, (Blade(1) << (i - 1) for (j, i) in enumerate(used) if (m >> (j - 1)) & 1 == 1); init = Blade(0))
              for m in 0:(1<<length(used))-1]
    a = zeros(length(blades), length(blades))
    for (j, b) in enumerate(blades), (k, v) in terms(gp(x, Multivector(x.algebra, [b], [1.0])))
        i = searchsortedfirst(blades, k)
        i <= length(blades) && blades[i] == k || throw(ArgumentError("The metric couples the basis vectors in use to others."))
        a[i, j] = v
    end
    s = svdvals(a)
    s[end] > 8length(blades) * eps() * s[1] || throw(GeometryError("The multivector is not invertible."))
    rhs = [1.0; zeros(length(blades) - 1)]
    f = lu(a)
    y = f \ rhs
    y += f \ (rhs - a * y)  # one step of iterative refinement
    y[abs.(y) .<= eps()*norm(y)] .= 0.0
    return from_sorted(x.algebra, blades, y)
end

"""
    inv(X)

`Y` with `X Y = Y X = 1`. If `X ~X` is a scalar it is [`versor_inverse`](@ref), and [`inverse_by_matrix`](@ref) otherwise.
Raises a `GeometryError` if X is not invertible.
"""
function Base.inv(x::Multivector)
    p = gp(x, reverse(x))
    s = scalar_part(p)
    size = max(enorm_squared(x), enorm(p))
    rest = enorm(p - s)
    is_null = abs(s) <= 1e-12size
    is_null && rest <= 1e-12max(abs(s), size) && throw(GeometryError("The multivector is not invertible: it is null."))
    return rest <= 1e-12abs(s) ? reverse(x) / s : inverse_by_matrix(x)
end
get_inverse(x::Multivector) = inv(x)

function Base.:^(x::Multivector, n::Integer)
    n < 0 && return inv(x)^(-n)
    result, base = one(x), x
    while n > 0
        isodd(n) && (result = gp(result, base))
        n >>= 1
        n > 0 && (base = gp(base, base))
    end
    return result
end
# Without this, x^-1 with a literal exponent is written as inv(x)^1.
Base.literal_pow(::typeof(^), x::Multivector, ::Val{N}) where {N} = x^N

"""
    dual(X, n = nothing)

`X ⌋ I⁻¹` with the pseudoscalar I of the first n basis vectors. It does not exist for a degenerate metric.
"""
dual(x::Multivector, n::Union{Nothing,Integer} = nothing) = lcp(x, pseudoscalar_inverse(x.algebra, n))
"""
    undual(X, n = nothing)

`X ⌋ I`, the inverse of [`dual`](@ref).
"""
undual(x::Multivector, n::Union{Nothing,Integer} = nothing) = lcp(x, pseudoscalar(x.algebra, n))
"""The [`dual`](@ref) with all basis vectors orthonormal. It exists for every metric."""
edual(x::Multivector, n::Union{Nothing,Integer} = nothing) = elcp(x, reverse(pseudoscalar(x.algebra, n)))
"""The inverse of [`edual`](@ref)."""
eundual(x::Multivector, n::Union{Nothing,Integer} = nothing) = elcp(x, pseudoscalar(x.algebra, n))

# ---------------------------------------------------------------------------------------------------- functions

# X² if it is a scalar, else nothing. Dropping the rest N of X² changes exp(X) by about N/2, so N is compared with the size of
# exp(X), which is at least 1. (Two nearly parallel vectors give a tiny blade whose square is mostly rounding error.)
function scalar_square(x::Multivector)
    square = gp(x, x)
    s = scalar_part(square)
    return enorm(square - s) <= 8eps() * max(1.0, enorm_squared(x)) ? s : nothing
end

"""
    exp(X)

The exponential for the geometric product. A scalar part becomes a factor, a multivector with a scalar square (such as a
2-blade) has a closed form, and everything else uses [`exp_by_taylor`](@ref).
"""
function Base.exp(x::Multivector)
    s = scalar_part(x)
    y = s == 0.0 ? x : x - s
    square = scalar_square(y)
    square === nothing && return exp_by_taylor(y) * exp(s)
    a = sqrt(abs(square))
    c, f = square < 0.0 ? (cos(a), NuGA.unnormalized_sinc(a)) : (cosh(a), NuGA.sinhc(a))
    return (y * f + c) * exp(s)
end

# first term + Σ ratio(1)⋯ratio(n) base^n · first term. The sum stops at a term that is negligible against the partial sum. This
# also ends it for nilpotent arguments, whose powers become exactly zero.
function power_series(first::Multivector, base::Multivector, ratio, tolerance::Real)
    c, power, total = 1.0, first, first
    for n in 1:300
        c *= ratio(n)
        power = gp(base, power)
        term = power * c
        total += term
        enorm(term) <= tolerance * max(1.0, enorm(total)) && return total
    end
    throw(ArgumentError("The power series did not converge."))
end

"""
    exp_by_taylor(X, tolerance = eps())

The exponential as `exp(X/2ˢ)^(2ˢ)` with `|X/2ˢ| ≤ 1/2`.
"""
function exp_by_taylor(x::Multivector, tolerance::Real = eps())
    m = enorm(x)
    isfinite(m) || throw(ArgumentError("The exponential needs finite coefficients."))
    s = m > 0.5 ? max(0, ceil(Int, log2(2m))) : 0
    r = power_series(one(x), x * ldexp(1.0, -s), n -> 1.0 / n, tolerance * 1e-3)
    for _ in 1:s
        r = gp(r, r)
    end
    return r
end
"""`X − X³/3! + …`"""
Base.sin(x::Multivector; tolerance::Real = eps()) = power_series(x, gp(x, x), n -> -1.0 / (2n * (2n + 1)), tolerance)
"""`1 − X²/2! + …`"""
Base.cos(x::Multivector; tolerance::Real = eps()) = power_series(one(x), gp(x, x), n -> -1.0 / ((2n - 1) * 2n), tolerance)
"""`X + X³/3! + …`"""
Base.sinh(x::Multivector; tolerance::Real = eps()) = power_series(x, gp(x, x), n -> 1.0 / (2n * (2n + 1)), tolerance)
"""`1 + X²/2! + …`"""
Base.cosh(x::Multivector; tolerance::Real = eps()) = power_series(one(x), gp(x, x), n -> 1.0 / ((2n - 1) * 2n), tolerance)

# ----------------------------------------------------------------------------------------- products as matrices

"""
    left_product_matrix(X, product = gp, n = nothing)

The matrix of `Y -> product(X, Y)` on the arrays of [`to_array`](@ref), where `product` is a function such as [`gp`](@ref),
[`op`](@ref), [`lcp`](@ref) or [`egp`](@ref).
"""
left_product_matrix(x::Multivector, product = gp, n::Union{Nothing,Integer} = nothing) = product_matrix(x, y -> product(x, y), n)
"""
    right_product_matrix(X, product = gp, n = nothing)

The matrix of `Y -> product(Y, X)`; see [`left_product_matrix`](@ref).
"""
right_product_matrix(x::Multivector, product = gp, n::Union{Nothing,Integer} = nothing) = product_matrix(x, y -> product(y, x), n)
function product_matrix(x::Multivector, f, n)
    n = dense_size(x, n)
    n <= MAX_MATRIX || throw(ArgumentError("Product matrices are limited to $MAX_MATRIX basis vectors."))
    image(b) = (y = f(Multivector(x.algebra, [Blade(b)], [1.0])); to_array(y isa Real ? scalar(x.algebra, y) : y, n))
    return reduce(hcat, [image(b) for b in 0:(1<<n)-1])
end

# -------------------------------------------------------------------------------------------------- comparisons

"""
    is_near_zero(X, tolerance = 1e-12)

True if no coefficient is larger than the tolerance in magnitude.
"""
is_near_zero(x::Multivector, tolerance::Real = 1e-12) = all(c -> abs(c) <= tolerance, x.coefficients)

"""
    isapprox(X, Y; rtol = 1e-9, atol = 1e-12)

True if every coefficient differs by at most `atol + rtol · |coefficient of Y|`. (NuGApy calls this `isclose`.)
"""
function Base.isapprox(x::Multivector, y::Multivector; rtol::Real = 1e-9, atol::Real = 1e-12)
    x.algebra == y.algebra || return false
    return all(b -> (c = coefficient(y, b); abs(coefficient(x, b) - c) <= atol + rtol * abs(c)), union(x.blades, y.blades))
end
Base.isapprox(x::Multivector, y::Real; kwargs...) = isapprox(x, scalar(x.algebra, y); kwargs...)
Base.isapprox(x::Real, y::Multivector; kwargs...) = isapprox(scalar(y.algebra, x), y; kwargs...)
Base.:(==)(x::Multivector, y::Multivector) = x.algebra == y.algebra && x.blades == y.blades && x.coefficients == y.coefficients
Base.:(==)(x::Multivector, y::Real) = x == scalar(x.algebra, y)
Base.:(==)(x::Real, y::Multivector) = y == x
Base.hash(x::Multivector, h::UInt) = hash(x.coefficients, hash(x.blades, hash(x.algebra, h)))

"""
    is_blade(X, tolerance = 1e-10)

True if X is the outer product of vectors.
"""
function is_blade(x::Multivector, tolerance::Real = 1e-10)
    try
        blade_factors(x, tolerance)
    catch e
        e isa GeometryError || rethrow()
        return false
    end
    return true
end

"""
    is_versor(X, tolerance = 1e-10)

True if X is even or odd, `X ~X` is a scalar other than zero, and X maps vectors to vectors.
"""
function is_versor(x::Multivector, tolerance::Real = 1e-10)
    !is_zero(x) && (is_even(x) || is_odd(x)) || return false
    p, size = gp(x, reverse(x)), enorm_squared(x)
    s = scalar_part(p)
    abs(s) > tolerance * size && enorm(p - s) <= tolerance * size || return false
    return all(1:span_dimension(x)) do i
        y = gp(gp(x, blade_term(x.algebra, i)), reverse(x))
        enorm(y - grade(y, 1)) <= tolerance * size
    end
end

# ---------------------------------------------------------------------------------------------------- operators

# x + s y for sorted terms
function add_scaled(x::Multivector, y::Multivector, s::Float64)
    check_same_algebra(x, y)
    blades, c = Blade[], Float64[]
    sizehint!(blades, length(x) + length(y)), sizehint!(c, length(x) + length(y))
    i, j = 1, 1
    while i <= length(x) || j <= length(y)
        bx = i <= length(x) ? x.blades[i] : typemax(Blade)
        by = j <= length(y) ? y.blades[j] : typemax(Blade)
        take_x, take_y = i <= length(x) && (bx <= by), j <= length(y) && (by <= bx)
        push!(blades, min(bx, by))
        push!(c, (take_x ? x.coefficients[i] : 0.0) + (take_y ? s * y.coefficients[j] : 0.0))
        i += take_x
        j += take_y
    end
    return from_sorted(x.algebra, blades, c)
end

Base.:+(x::Multivector, y::Multivector) = add_scaled(x, y, 1.0)
Base.:-(x::Multivector, y::Multivector) = add_scaled(x, y, -1.0)
Base.:+(x::Multivector, y::Real) = x + scalar(x.algebra, y)
Base.:+(x::Real, y::Multivector) = y + x
Base.:-(x::Multivector, y::Real) = x + (-y)
Base.:-(x::Real, y::Multivector) = -y + x
Base.:+(x::Multivector) = x
Base.:-(x::Multivector) = Multivector(x.algebra, x.blades, -x.coefficients)
Base.:*(x::Multivector, y::Multivector) = gp(x, y)
Base.:*(x::Multivector, y::Real) = from_sorted(x.algebra, x.blades, x.coefficients .* Float64(y))
Base.:*(x::Real, y::Multivector) = y * x
Base.:/(x::Multivector, y::Real) = from_sorted(x.algebra, x.blades, x.coefficients ./ Float64(y))
∧(x::Multivector, y::Union{Multivector,Real}) = op(x, y)
∧(x::Real, y::Multivector) = op(x, y)
Base.:|(x::Multivector, y::Union{Multivector,Real}) = lcp(x, y)
Base.:|(x::Real, y::Multivector) = lcp(x, y)

# --------------------------------------------------------------------------------------------------------- text

function Base.show(io::IO, x::Multivector)
    is_zero(x) && return print(io, "0")
    for (k, (indices, c)) in enumerate(x)
        print(io, k == 1 ? (c < 0 ? "-" : "") : c < 0 ? " - " : " + ", @sprintf("%g", abs(c)))
        isempty(indices) || print(io, "*", blade_name(blade_of(indices)[2]))
    end
end

"""
    to_ga_latex(X, subscripts = string.(1:128))

LaTeX text such as `2 + 3 \\boldsymbol{e}_{1,3}`, with a name for each basis vector.
"""
function to_ga_latex(x::Multivector, subscripts = nothing)
    is_zero(x) && return "0"
    io = IOBuffer()
    for (k, (indices, c)) in enumerate(x)
        print(io, k == 1 ? (c < 0 ? "-" : "") : c < 0 ? " - " : " + ", @sprintf("%.10g", abs(c)))
        names = subscripts === nothing ? indices : subscripts[indices]
        isempty(indices) || print(io, " \\boldsymbol{e}_{", join(names, ","), "}")
    end
    return String(take!(io))
end
