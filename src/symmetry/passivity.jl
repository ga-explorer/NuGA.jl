# Passivity, gain and stability (Theorems 19 to 21).
#
# An operator is passive if ⟨x, A x⟩ ≥ 0 for every x. The projection on a symmetry class never decreases the smallest eigenvalue of the
# symmetric part and never increases the gain.

"""The symmetric part `½(A + Aᵀ)`."""
symmetric_part(a::AbstractMatrix{<:Real}) = 0.5 * (a + a')

"""The passivity margin: the smallest eigenvalue of the symmetric part. It is negative if A is not passive."""
min_symmetric_eigenvalue(a::AbstractMatrix{<:Real}) = eigmin(Symmetric(symmetric_part(Matrix{Float64}(a))))

"""
    is_passive(A; tolerance = 1e-12)

True if `⟨x, A x⟩ ≥ 0` for every x. The argument is a real matrix, a [`RotatingFrameOperator`](@ref) (Theorem 20) or a
[`MemorylessPassivity`](@ref).
"""
is_passive(a::AbstractMatrix{<:Real}; tolerance::Real = 1e-12) = min_symmetric_eigenvalue(a) >= -tolerance
is_passive(op::RotatingFrameOperator; tolerance::Real = 1e-12) = min_augmented_hermitian_eigenvalue(op) >= -tolerance

"""The gain of an operator: its largest singular value."""
gain(a::AbstractMatrix{<:Number}) = opnorm(a)

"""
    certify_passivity(A, group)

Passivity of A from its projection on a symmetry class (Theorem 19c): the smallest eigenvalue of the symmetric part of A is at least
`margin − residual`. The result is a named tuple:

- `margin`: the passivity margin of the projection, `residual`: the gain of the rest, `frobenius_residual`: the norm of the rest,
- `lower_bound = margin − residual`,
- `certified`: A is strictly passive, `frobenius_certified`: the same with the norm, which is faster to compute.
"""
function certify_passivity(a::AbstractMatrix{<:Real}, g::SymmetryGroup)
    projected = average(g, a)
    margin, residual, frobenius_residual = min_symmetric_eigenvalue(projected), gain(a - projected), norm(a - projected)
    return (; margin, residual, frobenius_residual, lower_bound = margin - residual, certified = residual < margin,
            frobenius_certified = frobenius_residual < margin)
end

"""
    operator_from_surface(H)

The matrix on signals `vec(x')` of the balanced convolution with the transfer surface `H[k+1, m+1]`. It is passive exactly if the real part of H is
nowhere negative (Theorem 19a).
"""
function operator_from_surface(surface::AbstractMatrix{<:Number})
    n, period = size(surface)
    w = kron(dft_matrix(period), dft_matrix(n))
    a = w' * (vec(surface) .* w)
    maximum(abs, imag(a)) <= 1e-9 * max(1.0, maximum(abs, a)) ||
        throw(ArgumentError("The surface must satisfy H(−k, −m) = conj(H(k, m)), so that the operator is real."))
    return real(a)
end

"""The smallest real part of a transfer surface."""
min_real_part(surface::AbstractMatrix{<:Number}) = minimum(real, surface)

"""The surface `½(H + conj(H(−k, −m)))` of a real operator."""
symmetrize_surface(surface::AbstractMatrix{<:Number}) = 0.5 * (surface + conj(mirrored(surface)))

"""
    MemorylessPassivity(M)

A real 2 × 2 matrix as `r I + s J` plus a conjugate linear part of size |b|. It is passive exactly if `r ≥ |b|` (Theorem 20b), and then the share
[`rho_j`](@ref) of the conjugate part is at most `PASSIVE_RHO_BOUND = 1/√2`.
"""
struct MemorylessPassivity
    r::Float64
    s::Float64
    conjugate_magnitude::Float64
end
function MemorylessPassivity(m::AbstractMatrix{<:Real})
    size(m) == (2, 2) || throw(DimensionMismatch("A 2 × 2 matrix is needed."))
    return MemorylessPassivity((m[1, 1] + m[2, 2]) / 2, (m[2, 1] - m[1, 2]) / 2, hypot(m[1, 1] - m[2, 2], m[1, 2] + m[2, 1]) / 2)
end

"""The largest share of the conjugate part of a passive 2 × 2 matrix."""
const PASSIVE_RHO_BOUND = 1 / sqrt(2)

is_passive(m::MemorylessPassivity; tolerance::Real = 1e-15) = m.r >= m.conjugate_magnitude - tolerance
rho_j(m::MemorylessPassivity) = (size = hypot(m.r, m.s, m.conjugate_magnitude); size == 0 ? 0.0 : m.conjugate_magnitude / size)

"""
    BalancedStability(first_column)

The stability of `x' = A x` for a circulant matrix A, one test for each sequence (Theorem 21). A perturbation Δ with a gain below `margin`, balanced
or not, leaves the system stable. The fields are `loop::CirculantOperator`, `sequence_eigenvalues` and `margin`.
"""
struct BalancedStability
    loop::CirculantOperator
    sequence_eigenvalues::Vector{ComplexF64}
    margin::Float64
    BalancedStability(c::AbstractVector{<:Number}) = (z = CirculantOperator(c); new(z, z.eigenvalues, -maximum(real, z.eigenvalues)))
end

"""True if all eigenvalues of the balanced system have a negative real part."""
is_stable(b::BalancedStability) = b.margin > 0
"""True if the gain of a perturbation is below the stability margin."""
certifies(b::BalancedStability, perturbation::AbstractMatrix{<:Number}) = gain(perturbation) < b.margin
"""The largest real part of the eigenvalues of the perturbed matrix."""
spectral_abscissa(b::BalancedStability, perturbation::AbstractMatrix{<:Number}) = maximum(real, eigvals(b.loop.matrix + perturbation))
