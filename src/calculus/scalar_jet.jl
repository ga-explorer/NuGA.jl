# Real numbers that carry their derivatives.

"""
    ScalarJet(truncation, coefficients)

An immutable number with its derivatives, stored as the coefficients of a truncated series. [`value`](@ref)`(x)` is the number and
[`derivative`](@ref)`(x, k)` its derivative k. The operators and the usual functions (`sin`, `exp`, `sqrt`, `atan(y, x)`, …) are
defined for jets. Comparisons use the value only.

Create one with [`scalar_variable`](@ref), [`scalar_from_rates`](@ref) or [`constant_jet`](@ref).
"""
struct ScalarJet
    truncation::Truncation
    coefficients::Vector{Float64}
    function ScalarJet(t::Truncation, c::AbstractVector{<:Real})
        length(c) == length(t) || throw(DimensionMismatch("Expected $(length(t)) coefficients, got $(length(c))."))
        return new(t, c)
    end
end

"""
    constant_jet(truncation, value)

A number or a multivector whose derivatives are zero.
"""
constant_jet(t::Truncation, value::Real) = ScalarJet(t, [Float64(value); zeros(length(t) - 1)])
"""`value + rate·t` up to the given order in t."""
scalar_variable(value::Real, rate::Real = 1.0; order::Integer = 1) =
    ScalarJet(taylor_truncation(order), [Float64(value); Float64(rate); zeros(max(order - 1, 0))][1:order+1])
"""A number with its first derivatives along several directions."""
scalar_from_rates(value::Real, rates) = ScalarJet(direction_truncation(length(rates)), [Float64(value); Float64.(rates)])

"""The value of a jet, without the derivatives."""
value(x::ScalarJet) = x.coefficients[1]
value(x::Real) = x
"""
    derivative(jet, k = 1)

Derivative number k: the k-th derivative of a Taylor jet, or the derivative along direction k.
"""
derivative(x::ScalarJet, k::Integer = 1) = x.coefficients[k+1] * x.truncation.factors[k+1]
"""
    inner_derivative(jet, k = 1)

Derivative k of the inner series of a [`product_truncation`](@ref), as a series in the outer variables.
"""
function inner_derivative(x::ScalarJet, k::Integer = 1)
    t = x.truncation
    return ScalarJet(t.outer, x.coefficients[k+1:length(t.inner):end] * t.inner.factors[k+1])
end

Base.broadcastable(x::ScalarJet) = Ref(x)
Base.show(io::IO, x::ScalarJet) = print(io, "ScalarJet(", join((@sprintf("%g", c) for c in x.coefficients), ", "), ")")
# The same jet in a product that begins with its truncation. It does not depend on the other variables.
function embed(x, t::Truncation)
    x.truncation == t && return x
    c = fill(zero(x.coefficients[1]), length(t))
    c[1:stride_in(x.truncation, t):end] = x.coefficients
    return new_jet(x, t, c)
end
# Both jets with the same truncation
function align(x, y)
    x.truncation == y.truncation && return x, y
    t = common_truncation(x.truncation, y.truncation)
    return embed(x, t), embed(y, t)
end
new_jet(::ScalarJet, t::Truncation, c) = ScalarJet(t, c)
new_jet(x::ScalarJet, c) = ScalarJet(x.truncation, c)
with_value(x::ScalarJet, v::Real) = new_jet(x, [Float64(v); @view x.coefficients[2:end]])
lift(x::ScalarJet, v::Real) = constant_jet(x.truncation, v)

Base.:+(x::ScalarJet) = x
Base.:-(x::ScalarJet) = new_jet(x, -x.coefficients)
Base.:+(x::ScalarJet, y::ScalarJet) = ((x, y) = align(x, y); new_jet(x, x.coefficients + y.coefficients))
Base.:-(x::ScalarJet, y::ScalarJet) = ((x, y) = align(x, y); new_jet(x, x.coefficients - y.coefficients))
Base.:+(x::ScalarJet, y::Real) = with_value(x, value(x) + y)
Base.:+(x::Real, y::ScalarJet) = y + x
Base.:-(x::ScalarJet, y::Real) = x + (-y)
Base.:-(x::Real, y::ScalarJet) = -y + x
Base.:*(x::ScalarJet, y::Real) = new_jet(x, x.coefficients * Float64(y))
Base.:*(x::Real, y::ScalarJet) = y * x
Base.:/(x::ScalarJet, y::Real) = new_jet(x, x.coefficients / Float64(y))
Base.:/(x::Real, y::ScalarJet) = lift(y, x) / y
Base.inv(x::ScalarJet) = 1.0 / x
function Base.:*(x::ScalarJet, y::ScalarJet)
    x, y = align(x, y)
    a, b = x.coefficients, y.coefficients
    return new_jet(x, [sum(a[i] * b[j] for (i, j) in pairs) for pairs in x.truncation.pairs])
end
function Base.:/(x::ScalarJet, y::ScalarJet)
    x, y = align(x, y)
    a, b = x.coefficients, y.coefficients
    q = zeros(length(a))
    for (k, pairs) in enumerate(x.truncation.pairs)
        q[k] = (a[k] - sum((q[i] * b[j] for (i, j) in pairs if j != 1); init = 0.0)) / b[1]
    end
    return new_jet(x, q)
end

Base.isless(x::ScalarJet, y::ScalarJet) = isless(value(x), value(y))
Base.isless(x::ScalarJet, y::Real) = isless(value(x), y)
Base.isless(x::Real, y::ScalarJet) = isless(x, value(y))
Base.:(==)(x::ScalarJet, y::ScalarJet) = x.truncation == y.truncation && x.coefficients == y.coefficients
Base.hash(x::ScalarJet, h::UInt) = hash(x.coefficients, hash(x.truncation, h))

# Σ series[k]·(x - value)^(k-1), the function whose Taylor coefficients at the value are given
function compose_series(x::ScalarJet, series)
    nilpotent = with_value(x, 0.0)
    result = lift(x, series[end])
    for c in Iterators.reverse(series[1:end-1])
        result = result * nilpotent + c
    end
    return with_value(result, series[1])
end
# The function with the given value whose derivative is known as a function
function by_integration(slope, x::ScalarJet, v::Real)
    order = highest_order(x.truncation)
    order == 0 && return lift(x, v)
    d = slope(scalar_variable(value(x); order = order - 1)).coefficients
    return compose_series(x, [v; d ./ (1:order)])
end
function periodic(x::ScalarJet, cycle...)
    m = highest_order(x.truncation)
    return compose_series(x, [cycle[k%length(cycle)+1] / factorial(float(k)) for k in 0:m])
end
factorial(x::Float64) = prod(1.0:x; init = 1.0)
# The solution of y' = 1 + sign·y²
function riccati(x::ScalarJet, v::Real, sign::Real)
    c = [Float64(v)]
    for k in 0:highest_order(x.truncation)-1
        push!(c, ((k == 0) + sign * sum(c[i] * c[k+2-i] for i in 1:k+1)) / (k + 1))
    end
    return compose_series(x, c)
end

function Base.:^(x::ScalarJet, p::Real)
    v, whole = value(x), isinteger(p)
    v < 0 && !whole && throw(DomainError(v, "A negative number has no real power with a fractional exponent."))
    binomial = 1.0
    series = Float64[]
    for k in 0:highest_order(x.truncation)
        k > 0 && (binomial *= (p - k + 1) / k)
        if whole && 0 <= p < k
            push!(series, 0.0)
        else
            v == 0 && p < k && throw(DomainError(v, "x^$p has no derivative of order $k at zero."))
            push!(series, binomial * Float64(v)^(p - k))
        end
    end
    return compose_series(x, series)
end
Base.:^(x::ScalarJet, n::Integer) = x^Float64(n)
Base.:^(x::ScalarJet, p::ScalarJet) = exp(p * log(x))
Base.:^(x::Real, p::ScalarJet) = exp(p * log(x))
function Base.abs(x::ScalarJet)
    value(x) == 0 && any(!iszero, x.coefficients) && throw(DomainError(0.0, "|x| has no derivative at zero."))
    return value(x) < 0 ? -x : x
end
Base.exp(x::ScalarJet) = periodic(x, exp(value(x)))
Base.log(x::ScalarJet) = by_integration(inv, x, log(value(x)))
Base.sqrt(x::ScalarJet) = x^0.5
Base.sin(x::ScalarJet) = ((s, c) = sincos(value(x)); periodic(x, s, c, -s, -c))
Base.cos(x::ScalarJet) = ((s, c) = sincos(value(x)); periodic(x, c, -s, -c, s))
Base.sincos(x::ScalarJet) = (sin(x), cos(x))
Base.tan(x::ScalarJet) = riccati(x, tan(value(x)), 1.0)
Base.sinh(x::ScalarJet) = periodic(x, sinh(value(x)), cosh(value(x)))
Base.cosh(x::ScalarJet) = periodic(x, cosh(value(x)), sinh(value(x)))
Base.tanh(x::ScalarJet) = riccati(x, tanh(value(x)), -1.0)
Base.asin(x::ScalarJet) = by_integration(t -> ((1.0 - t) * (1.0 + t))^-0.5, x, asin(value(x)))
Base.acos(x::ScalarJet) = by_integration(t -> -((1.0 - t) * (1.0 + t))^-0.5, x, acos(value(x)))
Base.atan(x::ScalarJet) = by_integration(t -> inv(1.0 + t * t), x, atan(value(x)))
Base.asinh(x::ScalarJet) = by_integration(t -> (1.0 + t * t)^-0.5, x, asinh(value(x)))
Base.acosh(x::ScalarJet) = by_integration(t -> ((t - 1.0) * (t + 1.0))^-0.5, x, acosh(value(x)))
Base.atanh(x::ScalarJet) = by_integration(t -> inv((1.0 - t) * (1.0 + t)), x, atanh(value(x)))
Base.atan(y::ScalarJet, x::Real) = atan(y, lift(y, x))
Base.atan(y::Real, x::ScalarJet) = atan(lift(x, y), x)
function Base.atan(y::ScalarJet, x::ScalarJet)
    size = hypot(value(x), value(y))
    size == 0 && throw(DomainError(0.0, "The angle has no derivative at the origin."))
    c, s = value(x) / size, value(y) / size
    # The rotation by -angle puts the point on the positive x axis, where only the tangent of a tiny angle is left.
    turned = atan((y * c - x * s) / (x * c + y * s))
    return with_value(turned, atan(value(y), value(x)))
end
