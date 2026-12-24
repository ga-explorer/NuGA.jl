# The dihedral symmetry D_n of the channels: cyclic shifts P and the reversal R of the order of the phases (Theorem 12).
#
# Each plane of a pair of sequences is of complex type for the cyclic shifts but of real type for D_n. So on c copies of ℝⁿ the class is a sum
# of full matrix algebras of c × c real matrices, one for each piece. With the quarter turn it is the class of balanced reciprocal circuits.

"""
    DihedralPiece

An irreducible piece of D_n on ℝⁿ: a label and a matrix `basis` with one or two orthonormal vectors as columns.
"""
struct DihedralPiece
    label::String
    basis::Matrix{Float64}
end

"""The orthogonal projector on a [`DihedralPiece`](@ref)."""
piece_projector(p::DihedralPiece) = p.basis * p.basis'

check_phases(n::Integer) = n >= 3 || throw(ArgumentError("The dihedral symmetry needs n ≥ 3."))

"""D_n on a number of copies of ℝⁿ, one after the other."""
function dihedral_on_copies(n::Integer, copies::Integer)
    check_phases(n)
    space = copies == 1 ? "ℝ^$n" : "ℝ^$n ⊗ ℝ^$copies"
    return FiniteMatrixGroup("D$n on $space", [kron(eye(copies), cyclic_shift_matrix(n)), kron(eye(copies), reversal_matrix(n))])
end

"""D_n on ℝⁿ. The symmetric circulant matrices commute with it (dimension ⌊n/2⌋ + 1)."""
dihedral(n::Integer) = dihedral_on_copies(n, 1)

"""D_n on phasors ℝ²ⁿ without J. The class has the dimension 4(⌊n/2⌋ + 1) and is not commutative."""
dihedral_phase_shift(n::Integer) = dihedral_on_copies(n, 2)

"""D_n and quarter turns: balanced reciprocal circuits (dimension 2(⌊n/2⌋ + 1))."""
dihedral_phase_shift_with_quarter_turn(n::Integer) = ProductGroup(dihedral_phase_shift(n), quarter_turn(n), "D$n × U(1)_J on ℝ^$(2n)")

"""
    dihedral_on_circuits(n, circuits; include_reversal = true, include_circuit_swaps = false)

The symmetry of several circuits with n phases each, on phasors `[real; imag]` with circuit after circuit. Without the reversal it describes
circuits that are balanced but not transposed. `include_circuit_swaps` adds all permutations of identical circuits.
"""
function dihedral_on_circuits(n::Integer, circuits::Integer; include_reversal::Bool = true, include_circuit_swaps::Bool = false)
    check_phases(n)
    circuits >= 1 || throw(ArgumentError("At least one circuit is needed."))
    gens = [kron(eye(2circuits), cyclic_shift_matrix(n))]
    include_reversal && push!(gens, kron(eye(2circuits), reversal_matrix(n)))
    swaps = include_circuit_swaps && circuits > 1
    if swaps
        # A transposition and a cycle generate all permutations.
        push!(gens, kron(eye(2), kron(eye(circuits)[[2; 1; 3:circuits], :], eye(n))))
        circuits > 2 && push!(gens, kron(eye(2), kron(cyclic_shift_matrix(circuits), eye(n))))
    end
    name = string(include_reversal ? "D" : "ℤ", n, swaps ? " × S$circuits" : "")
    return ProductGroup(FiniteMatrixGroup("$name on $circuits circuits", gens), quarter_turn(circuits * n), "$name × U(1)_J on ℂ^$n ⊗ ℂ^$circuits")
end

"""The pieces of ℝⁿ for D_n: the zero sequence, the planes of the sequences (k, n − k), and for even n the alternating sequence."""
function dihedral_pieces(n::Integer)
    rows = permutedims(ClarkeTransform(n).matrix)
    pieces = [DihedralPiece("zero sequence", rows[:, 1:1])]
    append!(pieces, [DihedralPiece("plane of sequences ($k, $(n - k))", rows[:, 2k:2k+1]) for k in 1:(n-1)÷2])
    iseven(n) && push!(pieces, DihedralPiece("alternating sequence", rows[:, n:n]))
    return pieces
end

"""The [`IsotypicComponent`](@ref) list of D_n on copies of ℝⁿ: pieces of real type."""
dihedral_decomposition(n::Integer, copies::Integer = 1) =
    [IsotypicComponent(p.label, REAL, size(p.basis, 2), copies) for p in dihedral_pieces(n)]

"""The [`IsotypicComponent`](@ref) list of D_n with quarter turns on several circuits: pieces of complex type."""
dihedral_circuit_decomposition(n::Integer, circuits::Integer = 1) =
    [IsotypicComponent(p.label, COMPLEX, 2size(p.basis, 2), circuits) for p in dihedral_pieces(n)]

"""
    transfer_blocks(A, n, copies)

The real matrices M of size `copies` for every piece of an operator `A = Σ M ⊗ Π` that commutes with D_n on copies of ℝⁿ.
"""
function transfer_blocks(a::AbstractMatrix{<:Real}, n::Integer, copies::Integer)
    size(a) == (n * copies, n * copies) || throw(DimensionMismatch("The operator must be a square matrix of size n·copies."))
    return [(b = kron(eye(copies), p.basis[:, 1:1]); b' * a * b) for p in dihedral_pieces(n)]
end

"""The operator `Σ M ⊗ Π` of the matrices of [`transfer_blocks`](@ref)."""
function from_transfer_blocks(blocks::AbstractVector{<:AbstractMatrix}, n::Integer)
    pieces = dihedral_pieces(n)
    length(blocks) == length(pieces) || throw(DimensionMismatch("One matrix for each piece is needed."))
    return sum(kron(b, piece_projector(p)) for (b, p) in zip(blocks, pieces))
end
