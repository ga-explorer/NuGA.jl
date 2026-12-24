# The references: defining formulas in BigFloat arithmetic. Nothing here calls the numerical code of the library.

big_array(x) = BigFloat.(x)

"""
    relative_error(actual, expected, scale = 0)

`‖actual − expected‖` divided by the larger of `‖expected‖`, `scale` and the smallest normal number. Infinite for different sizes.
"""
function relative_error(actual, expected, scale::Real = 0.0)
    size(actual) == size(expected) || return Inf
    d = Float64(norm(big_array(actual) - big_array(expected)))
    return d == 0.0 ? 0.0 : d / max(Float64(norm(expected)), Float64(scale), floatmin())
end

# ------------------------------------------------------------------------------------------- exterior algebra

# A multivector is a vector of 2ⁿ coefficients. Bit i − 1 of the index minus 1 tells whether e_i is a factor.
bits(i::Integer) = i - 1
unit_scalar(n::Integer, w = 1) = (x = zeros(BigFloat, 1 << n); x[1] = w; x)

"""`x ∧ v` for the coefficients x of a multivector and a vector v."""
function wedge_vector(x::Vector{BigFloat}, v)
    y = zeros(BigFloat, length(x))
    for i in eachindex(x), j in eachindex(v)
        s, b = bits(i), 1 << (j - 1)
        (x[i] == 0 || s & b != 0) && continue
        # e_j passes the factors with larger subscripts.
        y[(s|b)+1] += isodd(count_ones(s >> j)) ? -x[i] * v[j] : x[i] * v[j]
    end
    return y
end

"""`v ⌋ x`, where `covector` is `M v`."""
function contract_vector(covector, x::Vector{BigFloat})
    y = zeros(BigFloat, length(x))
    for i in eachindex(x), j in eachindex(covector)
        s, b = bits(i), 1 << (j - 1)
        (x[i] == 0 || s & b == 0) && continue
        y[(s⊻b)+1] += isodd(count_ones(s & (b - 1))) ? -x[i] * covector[j] : x[i] * covector[j]
    end
    return y
end

wedge_columns(m, w = 1, n = size(m, 1)) = foldl(wedge_vector, (big_array(c) for c in eachcol(m)); init = unit_scalar(n, w))

"""Coefficients of a blade in the exterior algebra (the Plücker coordinates times the weight)."""
exterior(a::Subspace) = wedge_columns(basis_matrix(a), weight(a))

"""`A ⌋ x` for a blade A."""
contract_blade(m, a::Subspace, x) =
    foldr((q, y) -> contract_vector(m * big_array(q), y), collect(eachcol(basis_matrix(a))); init = x * big(weight(a)))

"""Multiply the part of each grade k by `f(k)`."""
by_grade(f, x) = [f(count_ones(bits(i))) * x[i] for i in eachindex(x)]
reverse_sign(k) = k % 4 >= 2 ? -1 : 1
reversed(x) = by_grade(reverse_sign, x)

blade_error(actual::Subspace, expected, scale::Real = 0.0) = relative_error(exterior(actual), expected, scale)

# ----------------------------------------------------------------------------------------------- linear maps

"""`Q (Qᵀ M Q)⁻¹ Qᵀ M`, the metric projection on the span of the columns of Q."""
function reference_projection(m, q)
    size(q, 2) == 0 && return zeros(BigFloat, size(m))
    b = big_array(q)
    return b * ((b' * m * b) \ (b' * m))
end

"""Exponential of a matrix from its Taylor series, after division by a power of 2."""
function reference_exp(l)
    a = big_array(l)
    s = max(0, ceil(Int, log2(max(Float64(norm(a)), floatmin()))) + 4)
    a /= big(2)^s
    term = result = Matrix{BigFloat}(I, size(a))
    for k in 1:60
        term = term * a / k
        result += term
        norm(term) < big(1e-70) && break
    end
    for _ in 1:s
        result = result * result
    end
    return result
end

"""Matrix of the reflection `x ↦ x − 2 ⟨n, x⟩/⟨n, n⟩ n`."""
function reference_reflection(m, normal)
    x = big_array(normal)
    c = m * x
    return I - 2 * x * c' / dot(x, c)
end

"""Product of the reflections in the columns of a matrix."""
reference_isometry(m, normals) =
    foldl((a, x) -> a * reference_reflection(m, x), eachcol(normals); init = Matrix{BigFloat}(I, size(m)))

"""`‖Aᵀ M A − M‖` relative to `‖A‖² ‖M‖`."""
isometry_error(m, a) = (b = big_array(a); Float64(norm(b' * m * b - m) / (norm(b)^2 * norm(m))))

"""Distance of the columns of x from the span of the columns of q, relative to the size of x."""
function span_error(q, x)
    b, y = big_array(q), big_array(x)
    return Float64(norm(y - b * ((b' * b) \ (b' * y))) / max(norm(y), floatmin()))
end
