# The rules for multiplying truncated power series.

"""
    Truncation

A truncation rule for the series of a jet, which stores a value and some of its derivatives as coefficients. It lists the
coefficients that exist and says which pairs of them contribute to each coefficient of a product:

- [`taylor_truncation`](@ref)`(m)`: one direction, all orders up to m;
- [`direction_truncation`](@ref)`(p)`: first derivatives along p directions, which share the computation of the value;
- [`multilinear_truncation`](@ref)`(r)`: the mixed derivative along r different directions, such as the second differential.
"""
struct Truncation
    kind::Symbol
    count::Int
    degrees::Vector{Int}                    # sorted so that a product never needs a later coefficient
    pairs::Vector{Vector{Tuple{Int,Int}}}   # pairs[k] holds the (i, j) with t_i t_j = t_k
    factors::Vector{Float64}                # derivative k is factors[k + 1] times coefficient k + 1
end
Base.:(==)(a::Truncation, b::Truncation) = a.kind == b.kind && a.count == b.count
Base.hash(t::Truncation, h::UInt) = hash(t.count, hash(t.kind, h))
Base.length(t::Truncation) = length(t.degrees)
Base.show(io::IO, t::Truncation) = print(io, "Truncation(:", t.kind, ", ", t.count, ")")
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
