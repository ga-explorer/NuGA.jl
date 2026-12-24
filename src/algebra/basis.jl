# Basis blades and the sign rules of their products.
#
# The basis blade e_{i₁} ∧ … ∧ e_{i_k} with i₁ < … < i_k is the integer whose bits i₁−1, …, i_k−1 are set. The integers have
# 128 bits, so an algebra has at most 128 basis vectors. (NuGApy has no limit because of Python's long integers.)

"""The bit mask of a basis blade: bit `i − 1` is set if the blade contains the basis vector `e_i`."""
const Blade = UInt128
const MAX_BASIS_VECTORS = 128

"""The number of basis vectors in a basis blade."""
grade_of(b::Integer) = count_ones(b)

"""The indices of the basis vectors in a basis blade, in ascending order."""
function indices_of(b::Integer)
    indices = Int[]
    while b != 0
        push!(indices, trailing_zeros(b) + 1)
        b &= b - one(b)
    end
    return indices
end

"""
    blade_of(indices) -> (sign, blade)

The wedge of basis vectors in the given order. The sign is 0 for a repeated index.
"""
function blade_of(indices)
    blade, sign = Blade(0), 1
    for i in indices
        1 <= i <= MAX_BASIS_VECTORS || throw(BoundsError(1:MAX_BASIS_VECTORS, i))
        bit = Blade(1) << (i - 1)
        blade & bit == 0 || return 0, Blade(0)
        isodd(count_ones(blade >> i)) && (sign = -sign)
        blade |= bit
    end
    return sign, blade
end

"""
    swap_parity_mask(a)

`a>>1 ⊻ a>>2 ⊻ …`. Sorting the indices of `e_A e_B` takes an odd number of swaps exactly if this mask and B have an odd number
of bits in common.
"""
function swap_parity_mask(a::Integer)
    s = a >> 1
    for shift in (1, 2, 4, 8, 16, 32, 64)
        s ⊻= s >> shift
    end
    return s
end

"""Sign of `e_A e_B = ± e_{A Δ B}` if all basis vectors square to +1."""
euclidean_gp_sign(a::Integer, b::Integer) = isodd(count_ones(swap_parity_mask(a) & b)) ? -1 : 1
"""Sign of the wedge of two basis blades, 0 if they share a basis vector."""
op_sign(a::Integer, b::Integer) = a & b != 0 ? 0 : euclidean_gp_sign(a, b)
"""The factor `(−1)^(k(k−1)/2)` of the reverse of grade k."""
reverse_sign(k::Integer) = k & 2 != 0 ? -1 : 1
"""The factor `(−1)^k` of the grade involution of grade k."""
grade_involution_sign(k::Integer) = isodd(k) ? -1 : 1
"""The factor `(−1)^(k(k+1)/2)` of the Clifford conjugate of grade k."""
clifford_conjugate_sign(k::Integer) = (k + 1) & 2 != 0 ? -1 : 1

# The products differ only in the pairs of basis blades that they keep: `is_product_term` for an orthogonal basis, and
# `product_grade`, the kept grade or -1, for any basis.
"""The names of the products of multivectors that are parts of the geometric product."""
const PRODUCTS = (:gp, :op, :lcp, :rcp, :sp, :fdp, :hip)

is_product_term(::Val{:gp}, a, b) = true
is_product_term(::Val{:op}, a, b) = a & b == 0
is_product_term(::Val{:lcp}, a, b) = a & b == a
is_product_term(::Val{:rcp}, a, b) = a & b == b
is_product_term(::Val{:sp}, a, b) = a == b
is_product_term(::Val{:fdp}, a, b) = a & b == a || a & b == b
is_product_term(::Val{:hip}, a, b) = a != 0 && b != 0 && is_product_term(Val(:fdp), a, b)

product_grade(::Val{:op}, r, s) = r + s
product_grade(::Val{:lcp}, r, s) = s >= r ? s - r : -1
product_grade(::Val{:rcp}, r, s) = r >= s ? r - s : -1
product_grade(::Val{:sp}, r, s) = r == s ? 0 : -1
product_grade(::Val{:fdp}, r, s) = abs(r - s)
product_grade(::Val{:hip}, r, s) = r > 0 && s > 0 ? abs(r - s) : -1

"""Text of a basis blade: `e124`, or `e(1,12)` with an index above 9."""
function blade_name(b::Integer)
    i = indices_of(b)
    return isempty(i) || i[end] <= 9 ? "e" * join(i) : "e(" * join(i, ",") * ")"
end
