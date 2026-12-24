# Determinants and other products as a mantissa and a separate exponent.
#
# A product of many factors can leave the range of a Float64 although the final result does not. Adding logarithms avoids
# that but loses digits: an error of eps * |log x| in the logarithm is a relative error of the same size in x.
# A mantissa in [1, 2) with an integer exponent has neither problem.

"""
    DeterminantData(value = 1.0, exponent = 0)

The immutable real number `value * 2^exponent`, stored as a mantissa in `[1, 2)` and an integer exponent.
It cannot overflow or underflow in a product. It unpacks as `sign, log_abs, value = d`.

See also [`from_product`](@ref), [`from_square_matrix`](@ref), [`value`](@ref), [`log_abs`](@ref) and
[`sqrt_of_abs`](@ref).
"""
struct DeterminantData
    mantissa::Float64
    exponent::Int
    function DeterminantData(x::Real = 1.0, exponent::Integer = 0)
        x = Float64(x)
        (x == 0.0 || !isfinite(x)) && return new(x + 0.0, 0)
        m, e = frexp(x)
        return new(2.0 * m, exponent + e - 1)
    end
end

ldexp_clamped(m::Float64, e::Integer) = ldexp(m, clamp(e, -10_000, 10_000))

"""The number as a `Float64`: ±Inf on overflow, 0 on underflow."""
value(d::DeterminantData) = ldexp_clamped(d.mantissa, d.exponent)

"""`log|x|`, also if `x` itself is outside the range of a `Float64`."""
function log_abs(d::DeterminantData)
    d.mantissa == 0.0 && return -Inf
    -1000 < d.exponent < 1000 && return log(abs(value(d)))
    return log(abs(d.mantissa)) + d.exponent * log(2.0)
end

"""`sqrt(|x|)`, also if `x` itself is outside the range of a `Float64`."""
function sqrt_of_abs(d::DeterminantData)
    m = abs(d.mantissa)
    isodd(d.exponent) && (m *= 2.0)
    return ldexp_clamped(sqrt(m), d.exponent >> 1)
end

Base.sign(d::DeterminantData) = isign(d.mantissa)
Base.:*(a::DeterminantData, b::DeterminantData) = DeterminantData(a.mantissa * b.mantissa, a.exponent + b.exponent)
Base.:*(a::DeterminantData, b::Real) = a * DeterminantData(b)
Base.:*(a::Real, b::DeterminantData) = b * a
function Base.:/(a::DeterminantData, b::DeterminantData)
    b.mantissa == 0.0 && throw(DivideError())
    return DeterminantData(a.mantissa / b.mantissa, a.exponent - b.exponent)
end
Base.:/(a::DeterminantData, b::Real) = a / DeterminantData(b)
Base.:-(a::DeterminantData) = DeterminantData(-a.mantissa, a.exponent)
Base.abs(a::DeterminantData) = DeterminantData(abs(a.mantissa), a.exponent)
Base.show(io::IO, d::DeterminantData) = print(io, "DeterminantData(", value(d), ")")

# Unpacking: sign, log_abs, value
Base.length(::DeterminantData) = 3
Base.iterate(d::DeterminantData, i::Int = 1) =
    i == 1 ? (sign(d), 2) : i == 2 ? (log_abs(d), 3) : i == 3 ? (value(d), 4) : nothing

"""
    from_product(factors) -> DeterminantData

Product of the numbers without overflow or underflow in between.
"""
from_product(factors) = foldl(*, factors; init = DeterminantData(1.0))

"""Product of the numbers as a `Float64`, without overflow or underflow in between."""
scaled_product(factors) = value(from_product(factors))

"""
    from_square_matrix(a, pivot_tolerance = 0.0) -> DeterminantData

Determinant by Gaussian elimination with partial pivoting. It is zero if a pivot column has no entry above the
tolerance. The determinant of an empty matrix is 1.
"""
function from_square_matrix(matrix::Mat, pivot_tolerance::Real = 0.0)
    a = Matrix{Float64}(matrix)
    n = LinearAlgebra.checksquare(a)
    result = DeterminantData(1.0)
    @inbounds for col in 1:n
        p = col - 1 + argmax(abs.(view(a, col:n, col)))
        abs(a[p, col]) > pivot_tolerance || return DeterminantData(0.0)
        if p != col
            for j in col:n
                a[col, j], a[p, j] = a[p, j], a[col, j]
            end
            result = -result
        end
        pivot = a[col, col]
        result *= pivot
        for i in col+1:n
            a[i, col] /= pivot
        end
        for j in col+1:n, i in col+1:n
            a[i, j] -= a[i, col] * a[col, j]
        end
    end
    return result
end

"""Sign of the determinant (1 for an empty matrix, 0 if a pivot is at most `zero_tolerance`)."""
determinant_sign(m::Mat, zero_tolerance::Real) = isempty(m) ? 1 : sign(from_square_matrix(m, zero_tolerance))

"""`w1 · w2 · det` without overflow or underflow in between."""
weighted_determinant(w1::Real, w2::Real, det::DeterminantData) = value(det * w1 * w2)

"""
    determinant_data(m, zero_tolerance = 0.0)

As [`from_square_matrix`](@ref), but a matrix that is singular to the relative tolerance has the determinant 0
instead of a value that consists of rounding errors.
"""
function determinant_data(m::Mat, zero_tolerance::Real = 0.0)
    isempty(m) && return DeterminantData(1.0)
    if zero_tolerance > 0.0
        scale = maximum(abs, diag(m))
        s = svdvals(m)
        s[1] > 0.0 && s[end] <= zero_tolerance * max(scale, 1.0) * s[1] && return DeterminantData(0.0)
    end
    return from_square_matrix(m)
end
