# The operators that commute with a symmetry: a numerical basis, and the prediction of Theorem 1.
#
# If the space is a sum of mᵢ copies of irreducible pieces of type 𝔻ᵢ ∈ {ℝ, ℂ, ℍ}, the operators that commute with the group are a sum of
# mᵢ × mᵢ matrices over 𝔻ᵢ, with the real dimension Σ mᵢ² dim 𝔻ᵢ.

"""
    IrreducibleType

The type of a real irreducible representation: `REAL`, `COMPLEX` or `QUATERNIONIC`. `Int(type)` is the dimension 1, 2 or 4 of its algebra.
"""
@enum IrreducibleType REAL = 1 COMPLEX = 2 QUATERNIONIC = 4

"""
    IsotypicComponent(label, type, irrep_dimension, multiplicity)

`multiplicity` copies of an irreducible piece with the dimension `irrep_dimension`.
"""
struct IsotypicComponent
    label::String
    type::IrreducibleType
    irrep_dimension::Int
    multiplicity::Int
end

"""The number of real parameters `m² dim 𝔻` of an operator on the component."""
transfer_dimension(c::IsotypicComponent) = c.multiplicity^2 * Int(c.type)

"""
    basis_commuting_with(matrices; relative_tolerance = 1e-10)

An orthonormal basis (in the Frobenius inner product) of all A with `A X = X A` for the given matrices, a vector of matrices.
"""
function basis_commuting_with(matrices; relative_tolerance::Real = 1e-10)
    isempty(matrices) && throw(ArgumentError("At least one matrix is needed."))
    d = size(first(matrices), 1)
    # vec(A X − X A) = C vec(A) with C = Xᵀ ⊗ I − I ⊗ X. The solutions are the null space of Σ CᵀC.
    gram = zeros(d^2, d^2)
    for x in matrices
        c = kron(transpose(x), eye(d)) - kron(eye(d), x)
        gram += c' * c
    end
    f = eigen(Symmetric(gram))
    limit = relative_tolerance * max(1.0, maximum(abs, f.values))
    return [reshape(v, d, d) for (value, v) in zip(f.values, eachcol(f.vectors)) if abs(value) <= limit]
end

"""An orthonormal basis of the operators that commute with a group, see [`basis_commuting_with`](@ref)."""
commutant_basis(g::SymmetryGroup; relative_tolerance::Real = 1e-10) = basis_commuting_with(generators(g); relative_tolerance)

"""The dimension of the space of operators that commute with a group."""
commutant_dimension(g::SymmetryGroup; relative_tolerance::Real = 1e-10) = length(commutant_basis(g; relative_tolerance))

"""The projection `Σ ⟨B, A⟩ B` for an orthonormal basis of operators. For a [`commutant_basis`](@ref) it is the group average."""
project_onto_basis(a::AbstractMatrix{<:Real}, basis) = sum((dot(b, a) * b for b in basis); init = zeros(size(a)))

"""The dimension `Σ mᵢ² dim 𝔻ᵢ` of the class of operators for a list of [`IsotypicComponent`](@ref)."""
schur_prediction(components) = sum(transfer_dimension, components)

"""The type of an irreducible representation, from the dimension of its commutant."""
function classify_irreducible(g::SymmetryGroup)
    d = commutant_dimension(g)
    d in (1, 2, 4) || throw(ArgumentError("The commutant has the dimension $d, so the representation is not irreducible."))
    return IrreducibleType(d)
end

"""
    OperatorClass(group)

The algebra of all real linear operators that commute with a symmetry. `A in class` tests an operator, `dimension(class)` is the number of free
parameters, and `rand([rng], class)` is a random member.
"""
struct OperatorClass{G<:SymmetryGroup}
    symmetry::G
end

"""
    dimension(class::OperatorClass)

The number of free real parameters of an operator of the class.
"""
dimension(c::OperatorClass) = commutant_dimension(c.symmetry)
commutant_basis(c::OperatorClass) = commutant_basis(c.symmetry)

"""
    is_member(class, A; tolerance = 1e-10)

True if A commutes with the generators of the symmetry within the relative tolerance. `A in class` uses the default tolerance.
"""
is_member(c::OperatorClass, a::AbstractMatrix{<:Real}; tolerance::Real = 1e-10) =
    all(norm(commutator_of(a, x)) <= tolerance * max(1.0, norm(a)) * max(1.0, norm(x)) for x in generators(c.symmetry))
Base.in(a::AbstractMatrix{<:Real}, c::OperatorClass) = is_member(c, a)
Base.rand(rng::AbstractRNG, c::OperatorClass) = (d = dimension(c.symmetry); average(c.symmetry, randn(rng, d, d)))
Base.rand(c::OperatorClass) = rand(default_rng(), c)

# ------------------------------------------------------------------------------------------- known decompositions

"""The cyclic shifts on copies of ℝⁿ: the zero sequence, the alternating sequence (even n), and the pairs of sequences (k, n − k)."""
function cyclic_decomposition(n::Integer, copies::Integer = 1)
    parts = [IsotypicComponent("zero sequence", REAL, 1, copies)]
    iseven(n) && push!(parts, IsotypicComponent("alternating sequence", REAL, 1, copies))
    return append!(parts, [IsotypicComponent("sequence pair ($k, $(n - k))", COMPLEX, 2, copies) for k in 1:(n-1)÷2])
end

"""The quarter turns on ℝ²ⁿ: n copies of ℂ."""
quarter_turn_decomposition(n::Integer) = [IsotypicComponent("ℂ with J", COMPLEX, 2, n)]

"""Cyclic shifts and quarter turns: one complex piece for each sequence."""
cyclic_with_quarter_turn_decomposition(n::Integer) = [IsotypicComponent("sequence $k", COMPLEX, 2, 1) for k in 0:n-1]

"""
    cyclic_with_quarter_turn_and_conjugation_decomposition(n)

Cyclic shifts, quarter turns and conjugation. The operators are the real circulant matrices. The conjugation maps the sequence k to n − k, so these
two are one piece of complex type. The zero sequence and, for even n, the alternating sequence are of real type.
"""
function cyclic_with_quarter_turn_and_conjugation_decomposition(n::Integer)
    parts = [IsotypicComponent("zero sequence", REAL, 2, 1)]
    iseven(n) && push!(parts, IsotypicComponent("alternating sequence", REAL, 2, 1))
    return append!(parts, [IsotypicComponent("sequence pair ($k, $(n - k))", COMPLEX, 4, 1) for k in 1:(n-1)÷2])
end

"""SO(n) on ℝⁿ: one piece, of complex type only for n = 2."""
special_orthogonal_decomposition(n::Integer) = [IsotypicComponent("ℝ^$n", n == 2 ? COMPLEX : REAL, n, 1)]

"""The torus on ℝ²ᵐ: m planes of complex type."""
torus_decomposition(planes::Integer) = [IsotypicComponent("plane $p", COMPLEX, 2, 1) for p in 1:planes]
