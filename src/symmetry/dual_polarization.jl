# Signals with two polarizations: the operators that do not depend on the polarization are quaternions (Theorem 13).
#
# A Jones vector (E_x, E_y) is stored as [Re E_x, Re E_y, Im E_x, Im E_y]. The operators that commute with SU(2) are spanned by I, the common phase
# rotation i, the antilinear map j: (E_x, E_y) -> (−conj(E_y), conj(E_x)), and k = i j.

"""The Pauli matrices σ_x, σ_y and σ_z."""
const PAULI = (ComplexF64[0 1; 1 0], ComplexF64[0 -im; im 0], ComplexF64[1 0; 0 -1])

"""The 4 × 4 matrices I, i, j, k that span the operators on Jones vectors that commute with SU(2)."""
const QUATERNION_BASIS = let i = quarter_turn_matrix(2), j = Float64[0 -1 0 0; 1 0 0 0; 0 0 0 1; 0 0 -1 0]
    (eye(4), i, j, i * j)
end

"""The real form of a complex 2 × 2 matrix that acts on each of several modes."""
on_modes(g::AbstractMatrix{<:Number}, modes::Integer = 1) = realify(kron(eye(modes), g))

mode_space(modes) = modes == 1 ? "ℝ⁴" : "ℝ⁴ ⊗ ℝ^$modes"

"""The quaternion group `Q₈ = ⟨iσ_x, iσ_y⟩` on Jones vectors of several modes."""
quaternion_group(modes::Integer = 1) = FiniteMatrixGroup("Q8 on $(mode_space(modes))", [on_modes(im * PAULI[k], modes) for k in 1:2])

"""
    SpecialUnitaryPolarizationGroup(modes = 1)

SU(2) on the Jones vectors of several modes. The average is that of the finite subgroup Q₈, which commutes with the same operators. Alias:
`special_unitary(modes)`.
"""
struct SpecialUnitaryPolarizationGroup <: SymmetryGroup
    name::String
    generators::Vector{Matrix{Float64}}
    finite::FiniteMatrixGroup
    function SpecialUnitaryPolarizationGroup(modes::Integer = 1)
        modes >= 1 || throw(ArgumentError("At least one mode is needed."))
        return new("SU(2) on $(mode_space(modes))", [on_modes(im * s, modes) for s in PAULI], quaternion_group(modes))
    end
end
average(g::SpecialUnitaryPolarizationGroup, a::AbstractMatrix{<:Real}) = average(g.finite, a)

"""Alias of [`SpecialUnitaryPolarizationGroup`](@ref). The class is that of quaternion matrices (dimension 4m²)."""
special_unitary(modes::Integer = 1) = SpecialUnitaryPolarizationGroup(modes)

"""U(2) on the Jones vectors of several modes. The class is that of complex matrices (dimension 2m²)."""
unitary(modes::Integer = 1) = ProductGroup(special_unitary(modes), quarter_turn(2modes), "U(2) on $(mode_space(modes))")

"""A random matrix of SU(2) with the uniform (Haar) distribution: `random_su2([rng])`."""
function random_su2(rng::AbstractRNG = default_rng())
    a, b, c, d = normalize(randn(rng, 4))
    return [complex(a, b) complex(-c, d); complex(c, d) complex(a, -b)]
end

"""The coefficients (a, b, c, d) of the average `a I + b i + c j + d k` of a 4 × 4 operator over SU(2)."""
function operator_to_quaternion(a::AbstractMatrix{<:Real})
    size(a) == (4, 4) || throw(DimensionMismatch("A 4 × 4 operator is needed."))
    return [dot(e, a) / 4 for e in QUATERNION_BASIS]
end

"""The operator `a I + b i + c j + d k` of four coefficients."""
operator_from_quaternion(q) = sum(collect(q) .* QUATERNION_BASIS)

"""
    passband_generators(T)

The generators of SU(2) on real signals of two channels, where the Hilbert transform has the role of i. Together with the time shifts they
commute exactly with the complex scalar filters (Theorem 13c).
"""
function passband_generators(period::Integer)
    h = hilbert_matrix(period)
    return [kron(h, real(PAULI[1])), kron(eye(period), real(im * PAULI[2])), kron(h, real(PAULI[3]))]
end

"""The dimension T + 1 of the class of [`passband_generators`](@ref) with time shifts, for an odd period."""
function predicted_time_invariant_class_dimension(period::Integer)
    isodd(period) || throw(ArgumentError("Use an odd period, which has no Nyquist frequency."))
    return period + 1
end

"""The [`IsotypicComponent`](@ref) list of SU(2) on several modes."""
su2_decomposition(modes::Integer = 1) = [IsotypicComponent("Jones space ℂ²", QUATERNIONIC, 4, modes)]
