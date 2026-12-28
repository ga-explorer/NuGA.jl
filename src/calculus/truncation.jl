# The rules for multiplying truncated power series.

"""
    Truncation

A truncation rule for the series of a jet, which stores a value and some of its derivatives as coefficients. It lists the
coefficients that exist and says which pairs of them contribute to each coefficient of a product:

- [`taylor_truncation`](@ref)`(m)`: one direction, all orders up to m;
- [`direction_truncation`](@ref)`(p)`: first derivatives along p directions, which share the computation of the value;
- [`multilinear_truncation`](@ref)`(r)`: the mixed derivative along r different directions, such as the second differential;
- [`product_truncation`](@ref)`(outer, inner)`: a series whose coefficients are series. A derivative of a function that contains a derivative
  needs it.
"""
struct Truncation
    kind::Symbol
    count::Int
    degrees::Vector{Int}                    # sorted so that a product never needs a later coefficient
    pairs::Vector{Vector{Tuple{Int,Int}}}   # pairs[k] holds the (i, j) with t_i t_j = t_k
    factors::Vector{Float64}                # derivative k is factors[k + 1] times coefficient k + 1
    outer::Union{Nothing,Truncation}        # the two factors of a product
    inner::Union{Nothing,Truncation}
end
Truncation(kind, count, degrees, pairs, factors) = Truncation(kind, count, degrees, pairs, factors, nothing, nothing)
Base.:(==)(a::Truncation, b::Truncation) = a.pairs === b.pairs || (a.kind == b.kind && a.count == b.count && a.outer == b.outer && a.inner == b.inner)
Base.hash(t::Truncation, h::UInt) = hash(t.inner, hash(t.outer, hash(t.count, hash(t.kind, h))))
Base.length(t::Truncation) = length(t.degrees)
Base.show(io::IO, t::Truncation) =
    t.outer === nothing ? print(io, "Truncation(:", t.kind, ", ", t.count, ")") : print(io, "product_truncation(", t.outer, ", ", t.inner, ")")
highest_order(t::Truncation) = maximum(t.degrees)

nonnegative(n::Integer, name) = n >= 0 ? Int(n) : throw(ArgumentError("The $name must not be negative."))

"""Coefficients of 1, t, t², …, t^order."""
function taylor_truncation(order::Integer)
    m = nonnegative(order, "order")
    return Truncation(:taylor, m, collect(0:m), [[(i, k + 1 - i) for i in 1:k] for k in 1:m+1], cumprod([1.0; 1:m]))
end
"""Coefficients of 1, t_1, …, t_count, where every product t_i t_j is zero."""
function direction_truncation(count::Integer)
    p = nonnegative(count, "number of directions")
    return Truncation(:directions, p, [0; ones(Int, p)], [[[(1, 1)]]; [[(1, k), (k, 1)] for k in 2:p+1]], ones(p + 1))
end
"""Coefficients of every product of different t_1, …, t_count, where t_i² = 0. The index of a coefficient is a bit mask plus 1."""
function multilinear_truncation(count::Integer)
    0 <= count <= 12 || throw(ArgumentError("The number of directions must be between 0 and 12."))
    masks = 0:(1<<count)-1
    pairs = [[(i + 1, (k ⊻ i) + 1) for i in 0:k if i & k == i] for k in masks]
    return Truncation(:multilinear, Int(count), count_ones.(masks), pairs, ones(length(masks)))
end
"""
    product_truncation(outer, inner)

Series in the variables of `inner`, whose coefficients are series in the variables of `outer`. Coefficient `i * length(inner) + j`, counted from
zero, belongs to coefficient i of the outer and j of the inner series.
"""
function product_truncation(outer::Truncation, inner::Truncation)
    m = length(inner)
    size = length(outer) * m
    size <= 1 << 14 || throw(ArgumentError("The nested derivatives need too many coefficients."))
    pairs = [[((a - 1) * m + c, (b - 1) * m + d) for (a, b) in p for (c, d) in q] for q in inner.pairs, p in outer.pairs]
    return Truncation(:product, size, vec([a + b for b in inner.degrees, a in outer.degrees]), vec(pairs), kron(outer.factors, inner.factors), outer, inner)
end
# The distance in t between the coefficients of s, or 0 if t is not a product that begins with s
function stride_in(s::Truncation, t::Truncation)
    stride = 1
    while t != s
        t.outer === nothing && return 0
        stride *= length(t.inner)
        t = t.outer
    end
    return stride
end
# The larger of two truncations, which must begin with the smaller one
function common_truncation(a::Truncation, b::Truncation)
    (a == b || stride_in(b, a) > 0) && return a
    stride_in(a, b) > 0 && return b
    throw(ArgumentError("The jets have different truncations."))
end
