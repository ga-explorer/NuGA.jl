# NuGA.Symmetry: operators that commute with a symmetry group

Written by `docs/make_reference.jl` from the docstrings.

- [`src/symmetry/causal.jl`](#srcsymmetrycausaljl)
- [`src/symmetry/commutant.jl`](#srcsymmetrycommutantjl)
- [`src/symmetry/dft_rotor.jl`](#srcsymmetrydft_rotorjl)
- [`src/symmetry/dihedral.jl`](#srcsymmetrydihedraljl)
- [`src/symmetry/dual_polarization.jl`](#srcsymmetrydual_polarizationjl)
- [`src/symmetry/groups.jl`](#srcsymmetrygroupsjl)
- [`src/symmetry/ladder.jl`](#srcsymmetryladderjl)
- [`src/symmetry/modes.jl`](#srcsymmetrymodesjl)
- [`src/symmetry/operators.jl`](#srcsymmetryoperatorsjl)
- [`src/symmetry/passivity.jl`](#srcsymmetrypassivityjl)
- [`src/symmetry/polarization.jl`](#srcsymmetrypolarizationjl)
- [`src/symmetry/steered.jl`](#srcsymmetrysteeredjl)
- [`src/symmetry/time_frequency.jl`](#srcsymmetrytime_frequencyjl)
- [`src/symmetry/transforms.jl`](#srcsymmetrytransformsjl)

## src/symmetry/causal.jl

Causal passivity of state-space models, and the exact stability margin of loops that are not normal.

### ModePassivity

    ModePassivity

The passivity of one mode.

- `mode`: the `Mode` of the ports, or `nothing` for a test without a symmetry.
- `margin`: the smallest eigenvalue of the Hermitian part of the transfer block over all frequencies, or `-Inf` if a pole forbids passivity.
- `frequency`: where the smallest value is, in radians for each unit of time, or for each step of a discrete model.
- `is_passive`.

### CausalPassivity

The result of `passivity`, with one `ModePassivity` in `modes` for each mode.

### is_passive

True if the device never gives back more energy than it got.

    is_passive(A; tolerance = 1e-12)

True if `⟨x, A x⟩ ≥ 0` for every x. The argument is a real matrix, a `RotatingFrameOperator` (Theorem 20) or a
`MemorylessPassivity`.

### worst

The mode with the smallest margin.

### margin

The resistance that can be taken away from every port without losing passivity, or the margin of a `StabilityMargin`.

### StateSpaceModel

    StateSpaceModel(A, B, C, D; is_discrete = false)

The system `x' = A x + B u`, `y = C x + D u`. For a discrete model, x' is the next state.

See `response`, `passivity`, `storage` and `discretized`.

### response

    response(model, frequency)

The transfer matrix at a frequency, in radians for each unit of time or for each step.

### discretized

    discretized(model, rate)

The discrete model with `s = rate · (z − 1) / (z + 1)`.

This bilinear transform keeps passivity, the margin and the storage function. For steps of the time T, the rate is 2/T.

### passivity

    passivity(model, group = nothing; tolerance = 1e-9)

Tests if a `StateSpaceModel` is passive, with one small test for each mode of a symmetry of the ports. The result is a
`CausalPassivity`.

The model is passive if and only if its transfer matrix is positive real. That includes lossless parts, whose poles are on the boundary of the
stability region: these poles must be simple, and their residues must be positive semidefinite. They have no influence on the margin.

`group` acts on the ports, and the transfer matrix must commute with it. `tolerance` is relative to the size of the transfer matrix.

### storage

    storage(model)

The smallest matrix X for which `½ xᵀ X x` is a storage function: it never grows by more than the supplied `uᵀ y`.

The Riccati equation is the one of a Kalman filter for the transposed system. The model must be real, strictly passive and stable.

### ModeMargin

    ModeMargin

The stability of one mode.

- `mode`: the `Mode`, or `nothing` for a test without a symmetry.
- `margin`: the size of the smallest complex perturbation of the block that moves an eigenvalue to the boundary of the stability region. Zero if the
  block is not stable.
- `frequency`: the frequency at which it does.
- `eigenvalue_margin`: the distance of the eigenvalues from the boundary, which is the margin of a normal block (Theorem 21). It is negative if the
  block is not stable.

### StabilityMargin

    StabilityMargin(matrix, group = nothing; is_discrete = false, tolerance = 1e-9)

The unbalance margin of any state matrix, computed for each mode of its symmetry.

`x' = (A + Δ) x` is stable for every perturbation with `‖Δ‖₂ < margin(result)`, balanced or not. A complex Δ of this size exists that makes it
unstable, see `smallest_perturbation`. For real perturbations the true margin can be larger. If A is normal, the result is the one of
`BalancedStability`. If not, the distance of the eigenvalues from the boundary is too large.

`group` must commute with A. Without it, the matrix is one block. For `is_discrete`, x' is the next state.

### eigenvalue_margin

The distance of the eigenvalues from the boundary of the stability region.

### smallest_perturbation

    smallest_perturbation(result::StabilityMargin)

A complex matrix Δ with `‖Δ‖₂ = margin(result)` for which A + Δ has an eigenvalue on the boundary.

## src/symmetry/commutant.jl

The operators that commute with a symmetry: a numerical basis, and the prediction of Theorem 1.

### IrreducibleType

    IrreducibleType

The type of a real irreducible representation: `REAL`, `COMPLEX` or `QUATERNIONIC`. `Int(type)` is the dimension 1, 2 or 4 of its algebra.

### IsotypicComponent

    IsotypicComponent(label, type, irrep_dimension, multiplicity)

`multiplicity` copies of an irreducible piece with the dimension `irrep_dimension`.

### transfer_dimension

The number of real parameters `m² dim 𝔻` of an operator on the component.

### basis_commuting_with

    basis_commuting_with(matrices; relative_tolerance = 1e-10)

An orthonormal basis (in the Frobenius inner product) of all A with `A X = X A` for the given matrices, a vector of matrices.

### commutant_basis

An orthonormal basis of the operators that commute with a group, see `basis_commuting_with`.

### commutant_dimension

The dimension of the space of operators that commute with a group.

### project_onto_basis

The projection `Σ ⟨B, A⟩ B` for an orthonormal basis of operators. For a `commutant_basis` it is the group average.

### schur_prediction

The dimension `Σ mᵢ² dim 𝔻ᵢ` of the class of operators for a list of `IsotypicComponent`.

### classify_irreducible

The type of an irreducible representation, from the dimension of its commutant.

### OperatorClass

    OperatorClass(group)

The algebra of all real linear operators that commute with a symmetry. `A in class` tests an operator, `dimension(class)` is the number of free
parameters, and `rand([rng], class)` is a random member.

### dimension

    dimension(class::OperatorClass)

The number of free real parameters of an operator of the class.

    dimension(group)

The dimension D of the space on which a `SymmetryGroup` acts.

    dimension(modes::ModeDecomposition)

The dimension of the operator class, Σ m² dim 𝔻.

### is_member

    is_member(class, A; tolerance = 1e-10)

True if A commutes with the generators of the symmetry within the relative tolerance. `A in class` uses the default tolerance.

### cyclic_decomposition

The cyclic shifts on copies of ℝⁿ: the zero sequence, the alternating sequence (even n), and the pairs of sequences (k, n − k).

### quarter_turn_decomposition

The quarter turns on ℝ²ⁿ: n copies of ℂ.

### cyclic_with_quarter_turn_decomposition

Cyclic shifts and quarter turns: one complex piece for each sequence.

### cyclic_with_quarter_turn_and_conjugation_decomposition

    cyclic_with_quarter_turn_and_conjugation_decomposition(n)

Cyclic shifts, quarter turns and conjugation. The operators are the real circulant matrices. The conjugation maps the sequence k to n − k, so these
two are one piece of complex type. The zero sequence and, for even n, the alternating sequence are of real type.

### special_orthogonal_decomposition

SO(n) on ℝⁿ: one piece, of complex type only for n = 2.

### torus_decomposition

The torus on ℝ²ᵐ: m planes of complex type.

## src/symmetry/dft_rotor.jl

The discrete Fourier transform as a rotation: its eigenspaces, its logarithm, fractional powers and its lift to the spin group.

### predicted_dft_multiplicities

    predicted_dft_multiplicities(N)

The multiplicities of the eigenvalues 1, −1, −i and i of the unitary N-point DFT (McClellan and Parks), a named tuple
`(one, minus_one, minus_j, j)`.

### dft_eigenvalue_angle

    dft_eigenvalue_angle(eigenvalue, alternative_branch = false)

The angle of an eigenvalue `:one`, `:minus_one`, `:minus_j` or `:j`: 0, π (−π on the alternative branch), −π/2 or π/2.

### DftCartanStructure

    DftCartanStructure(N)

The N-point DFT as `exp(iK)` with the real symmetric logarithm `K = (π/4)(I + R − 2H)` (Theorem 11), where H is the Hartley matrix and R the
`reversal_matrix`. The projectors on the eigenspaces are `¼(I ± H)(I ± R)`, so no eigenvector is computed. The fields are `dft`,
`hartley`, `reversal`, `logarithm` and `alternative_logarithm`.

### eigenvalue_projector

The orthogonal projector on the eigenspace of an eigenvalue (`:one`, `:minus_one`, `:minus_j`, `:j`), a real symmetric matrix.

### multiplicity

The multiplicity of an eigenvalue.

The number m of copies of the irreducible piece.

### multiplicities

The multiplicities of all eigenvalues, a named tuple `(one, minus_one, minus_j, j)`.

### real_eigenbasis

Real orthonormal eigenvectors of an eigenvalue, as columns.

### eigenblade

The bivector of an eigenspace: the skew matrix `[0 −P; P 0]` with the projector P.

### dft_generator

    dft_generator(cartan)

The skew matrix `[0 −K; K 0]` whose exponential is the real form of the DFT.

### fractional_power

    fractional_power(cartan, t, alternative_branch = false)

The fractional Fourier transform: a group in t with the identity at t = 0 and the DFT at t = 1.

### real_fractional_path

The real form of `fractional_power`.

### predicted_commutant_dimension

The dimension of the space of real operators that commute with the DFT, `(2m₁)² + (2m₋₁)² + 2(m_j + m₋ⱼ)²` (Corollary 11.1).

### predicted_spin_lift_period

    spin_lift_period(cartan)
    predicted_spin_lift_period(N)

The order of the DFT in the spin group: 8 for N ≡ 0 or 3 (mod 4), and 4 otherwise (Corollary 11.2).

### spin_lift_period

Same function as above.

### spin_lift_scalar_part

The product of `cos(θ/2)` over all eigenvalues. It is zero, because −1 is always an eigenvalue.

### RealifiedDftRotor

    RealifiedDftRotor(N)

The real form of the unitary DFT: a rotation of ℝ²ᴺ with the angles 0, ±π/2 and π whose fourth power is the identity (Theorem 7).
`complex_matrix` and `matrix` are the two forms, and `cartan` is the `DftCartanStructure`.

### eigenvalue_multiplicities

The multiplicities of the eigenvalues, computed from the ranks of `F − λI`.

### jordan_wigner_gammas

    jordan_wigner_gammas(m)

2m anticommuting matrices of size 2ᵐ with the square I: the generators of the Clifford algebra of ℝ²ᵐ.

### SpinLift

    SpinLift(B)

The spinor matrix `exp(¼ Σ B_ab γ_a γ_b)` of the rotation `exp(B)` for a skew matrix B of even size 2m. The spinor has the size 2ᵐ, so m must
be small. The fields are `generator`, `gammas`, `spinor` and `rotation`.

### embed

The matrix `Σ vₐ γₐ` of a vector.

### vector_action_error

The largest distance of `S γ_b S⁻¹` from the matrix of the rotated vector. It is zero up to rounding.

### spinor_scalar_part

The scalar part of the spinor.

### spinor_period

    spinor_period(lift; max_period = 16, tolerance = 1e-9)

The smallest p with `Sᵖ = I`, or 0 if there is none up to `max_period`.

### closed_product

    closed_product(cartan, gammas)

The spinor of the DFT as a product over its invariant planes (Theorem 11d). It is equal to that of `SpinLift` up to the sign.

## src/symmetry/dihedral.jl

The dihedral symmetry D_n of the channels: cyclic shifts P and the reversal R of the order of the phases (Theorem 12).

### DihedralPiece

    DihedralPiece

An irreducible piece of D_n on ℝⁿ: a label and a matrix `basis` with one or two orthonormal vectors as columns.

### piece_projector

The orthogonal projector on a `DihedralPiece`.

### dihedral_on_copies

D_n on a number of copies of ℝⁿ, one after the other.

### dihedral

D_n on ℝⁿ. The symmetric circulant matrices commute with it (dimension ⌊n/2⌋ + 1).

### dihedral_phase_shift

D_n on phasors ℝ²ⁿ without J. The class has the dimension 4(⌊n/2⌋ + 1) and is not commutative.

### dihedral_phase_shift_with_quarter_turn

D_n and quarter turns: balanced reciprocal circuits (dimension 2(⌊n/2⌋ + 1)).

### dihedral_on_circuits

    dihedral_on_circuits(n, circuits; include_reversal = true, include_circuit_swaps = false)

The symmetry of several circuits with n phases each, on phasors `[real; imag]` with circuit after circuit. Without the reversal it describes
circuits that are balanced but not transposed. `include_circuit_swaps` adds all permutations of identical circuits.

### dihedral_pieces

The pieces of ℝⁿ for D_n: the zero sequence, the planes of the sequences (k, n − k), and for even n the alternating sequence.

### dihedral_decomposition

The `IsotypicComponent` list of D_n on copies of ℝⁿ: pieces of real type.

### dihedral_circuit_decomposition

The `IsotypicComponent` list of D_n with quarter turns on several circuits: pieces of complex type.

### transfer_blocks

    transfer_blocks(A, n, copies)

The real matrices M of size `copies` for every piece of an operator `A = Σ M ⊗ Π` that commutes with D_n on copies of ℝⁿ.

### from_transfer_blocks

The operator `Σ M ⊗ Π` of the matrices of `transfer_blocks`.

## src/symmetry/dual_polarization.jl

Signals with two polarizations: the operators that do not depend on the polarization are quaternions (Theorem 13).

### PAULI

The Pauli matrices σ_x, σ_y and σ_z.

### QUATERNION_BASIS

The 4 × 4 matrices I, i, j, k that span the operators on Jones vectors that commute with SU(2).

### on_modes

The real form of a complex 2 × 2 matrix that acts on each of several modes.

### quaternion_group

The quaternion group `Q₈ = ⟨iσ_x, iσ_y⟩` on Jones vectors of several modes.

### SpecialUnitaryPolarizationGroup

    SpecialUnitaryPolarizationGroup(modes = 1)

SU(2) on the Jones vectors of several modes. The average is that of the finite subgroup Q₈, which commutes with the same operators. Alias:
`special_unitary(modes)`.

### special_unitary

Alias of `SpecialUnitaryPolarizationGroup`. The class is that of quaternion matrices (dimension 4m²).

### unitary

U(2) on the Jones vectors of several modes. The class is that of complex matrices (dimension 2m²).

### random_su2

A random matrix of SU(2) with the uniform (Haar) distribution: `random_su2([rng])`.

### operator_to_quaternion

The coefficients (a, b, c, d) of the average `a I + b i + c j + d k` of a 4 × 4 operator over SU(2).

### operator_from_quaternion

The operator `a I + b i + c j + d k` of four coefficients.

### passband_generators

    passband_generators(T)

The generators of SU(2) on real signals of two channels, where the Hilbert transform has the role of i. Together with the time shifts they
commute exactly with the complex scalar filters (Theorem 13c).

### predicted_time_invariant_class_dimension

The dimension T + 1 of the class of `passband_generators` with time shifts, for an odd period.

### su2_decomposition

The `IsotypicComponent` list of SU(2) on several modes.

## src/symmetry/groups.jl

Symmetry groups: compact groups that act on ℝᴰ by orthogonal matrices.

### realify

    realify(m)

The real matrix `[Re M  −Im M; Im M  Re M]` that acts on `[real(u); imag(u)]` as M acts on u.

### to_realified

The vector `[real(z); imag(z)]` of a phasor vector.

### from_realified

The inverse of `to_realified`.

### quarter_turn_matrix

J on ℝ²ⁿ: multiplication of a phasor vector by i. `J² = −I`.

### conjugation_matrix

K on ℝ²ⁿ: complex conjugation of a phasor vector. It anticommutes with J.

### cyclic_shift_matrix

The matrix P with `(P u)ᵢ = uᵢ₋₁`: phase a goes to b, b to c, and so on.

### reversal_matrix

The matrix R with `(R u)ᵢ = u₋ᵢ`, for indices from 0 modulo n: phase a stays and the order of the phases is reversed.

### SymmetryGroup

    SymmetryGroup

A compact group that acts on ℝᴰ by orthogonal matrices. Every group has

- `dimension``(group)`: D,
- `generators``(group)`: matrices X so that A commutes with the group exactly if `A X = X A` for all of them,
- `average``(group, A)`: the mean of `g A g⁻¹` over the group (Haar average).

### generators

    generators(group)

The matrices that an operator must commute with: generators of a finite group, or of the Lie algebra of a connected group.

### average

    average(group, A)

The mean of `g A g⁻¹` over the group. It is the orthogonal projection of A, in the Frobenius inner product, onto the operators that
commute with the group (Theorem 2).

### FiniteMatrixGroup

    FiniteMatrixGroup(name, generators; max_order = 20000)

The finite group of all products of some orthogonal matrices. `elements` is the list of its matrices, and `length(group)` its order.

### character_prediction

    character_prediction(group::FiniteMatrixGroup)

The mean of `tr(g)²`, which is the dimension of the space of operators that commute with the group.

### CircleGroup

    CircleGroup(name, J)

The group `{exp(φJ)}` of a matrix with `J² = −I`. The average is the part of an operator that commutes with J.

### RotationGroup

    RotationGroup(n)

The group SO(n) on ℝⁿ. For n ≥ 3 only multiples of the identity commute with it (Corollary 1.1). Alias: `special_orthogonal(n)`.

### TorusGroup

    TorusGroup(m)

The rotations of ℝ²ᵐ in the m coordinate planes `(e₂ₚ₋₁, e₂ₚ)`, each by its own angle (Corollary 1.2). Alias: `tops_torus(m)`.

### ProductGroup

    ProductGroup(first, second, name = …)

The group of all products of two symmetries of the same space that commute with each other. The average is the average of the averages.

### PermutationGroup

    PermutationGroup(n)

All permutations of the coordinates of ℝⁿ. For n ≥ 2, only the matrices `a I + b 1 1ᵀ` commute with them. Alias: `phase_permutations(n)`.

### LiftedChannelGroup

    LiftedChannelGroup(channel_group, T)

A group that acts on the channels of a signal, in the same way on each of the T samples. Alias: `lift_to_signals`.

### cyclic_channel_shift

The cyclic shifts of n channels on ℝⁿ. The circulant matrices commute with it (dimension n).

### cyclic_phase_shift

The cyclic shifts of n phases on phasors ℝ²ⁿ, without J. The class has the dimension 4n.

### quarter_turn

The multiplication of phasors by `exp(iφ)`. The complex linear maps commute with it (dimension 2n²).

### phasor_conjugation

The group of complex conjugation on phasors ℝ²ⁿ.

### cyclic_phase_shift_with_quarter_turn

Cyclic shifts and quarter turns: balanced circuits, with one complex gain for each sequence (dimension 2n).

### cyclic_phase_shift_with_quarter_turn_and_conjugation

    cyclic_phase_shift_with_quarter_turn_and_conjugation(n)

Cyclic shifts, quarter turns and conjugation: the real circulant matrices, with conjugate gains for the sequences k and n − k (dimension n). It is
built from the powers of J instead of
all `exp(φJ)`, which have the same average.

### special_orthogonal

Alias of `RotationGroup`.

### tops_torus

Alias of `TorusGroup`.

### phase_permutations

All permutations of n phases: devices that treat every pair of phases in the same way.

### dual_three_phase

    dual_three_phase(reciprocal = false)

Two three-phase windings a₁b₁c₁ and a₂b₂c₂ whose axes are 30° apart, on the six phase quantities.

A turn by 30° maps a₁ to a₂, and a₂ to −c₁, because the axis at 60° is opposite to the one at 240°. The group has 12 elements and three planes: one
for the fundamental and the harmonics 12k ± 1, one for the harmonics 12k ± 5, and one for the zero sequences and the harmonics 12k ± 3. With
`reciprocal` the group also has the reflection that keeps the axis of a₁.

### time_shift

The time shifts of a signal with period T and N channels. The periodic convolutions commute with it (Theorem 3).

### twisted_shift_matrix

    twisted_shift_matrix(T, base_bin, s)

The complex matrix of `(T_s z)(t) = exp(iω₀s) z(t − s)` with `ω₀ = 2π base_bin / T`.

### twisted_time_shift

The twisted shifts on a complex signal in real form ℝ²ᵀ: the time shifts as seen in a rotating frame.

### plain_shift_on_complex_signal

The time shift by s samples of a complex signal in real form ℝ²ᵀ.

### lift_to_signals

Alias of `LiftedChannelGroup`.

### channel_and_time

A channel symmetry together with all time shifts, the symmetry of Theorem 3.

## src/symmetry/ladder.jl

The ladder of operator classes: less symmetry gives a larger class (Table 4 and Corollary 1.3).

### LADDER_TABLE

    LADDER_TABLE

The table of symmetries: named tuples with the symmetry, its class of operators, the transform, the transfer object and the source in the C#
documentation.

### PhasorRung

    PhasorRung(name, group, class_dimension)

A step of the ladder on phasors ℝ²ⁿ: a symmetry group and the predicted dimension of its class.

### cyclic_rungs

The steps with cyclic shifts, from the real circulant matrices (dimension n) to all complex linear maps (2n²).

### dihedral_rungs

The steps with cyclic shifts and the reversal of the phase order.

### circuit_rungs

The steps for several circuits with n phases each.

### classify

    classify(A, rungs = cyclic_rungs(n))

The distance `rho` of an operator on phasors from the class of each step: a list of pairs `step => ρ`.

### SymmetrySignalModel

    SymmetrySignalModel(symmetry, T, N)

A signal model given by one symmetry on `T × N` signals: the shifts are the generators of the symmetry and the filters are the operators that
commute with it, `filters::OperatorClass`. Use `project` and `rho` with `model.symmetry` for the nearest filter and the distance.

### cyclic_periodic_model

    cyclic_periodic_model(N, T)

The model of balanced periodic signals with N channels. Its Fourier transform is `joint_dft`, and the response of a filter is
`transfer_surface`.

### is_filter

True if an operator is a filter of the model, that is, commutes with its symmetry.

### nearest_filter

The filter of the model that is nearest to an operator.

### random_filter

A random filter of the model: `random_filter([rng], model)`.

## src/symmetry/modes.jl

The decomposition of a space into the modes of any symmetry group, computed numerically (Theorem 1).

### Mode

    Mode

All copies of one irreducible piece, from a `ModeDecomposition`.

- `type`: the numbers that commute with the group on one piece, an `IrreducibleType`.
- `basis`: `basis[:, a, i]` is the vector i of the copy a. The vectors are orthonormal, and the group acts on i in the same way for every a. For
  complex and quaternion modes the vectors i come in groups `v, Iv` or `v, Iv, Jv, Kv`.

See `multiplicity`, `irrep_dimension`, `block_size`, `repetitions`, `block`, `mode_operator`,
`mode_coordinates` and `projector`.

### irrep_dimension

The real dimension of the irreducible piece.

### block_size

The number of rows of `block`: m, or 2m for a quaternion mode.

### repetitions

How often an operator of the class repeats its block.

### component

The mode as a term of Theorem 1, an `IsotypicComponent`.

### analysis

    analysis(mode)

The matrices Uᵢ of the coordinates `zᵢ = Uᵢ x`, one for each repetition.

An operator of the class maps every zᵢ to `B zᵢ` with the same block B. The coordinates are real for a real mode and complex otherwise.

### mode_coordinates

The coordinates of a vector in a mode, one column for each repetition.

### mode_vector

The part of a vector in a mode, from its `mode_coordinates`.

### block

    block(mode, matrix)

The transfer block of the nearest operator of the class. It is real, complex, or complex with 2 × 2 quaternion parts.

### coefficients

The matrix over ℝ, ℂ or ℍ of the nearest operator of the class. The last index counts the parts 1, i, j and k.

### block_of

The transfer block with the given matrix over ℝ, ℂ or ℍ, the inverse of `coefficients`.

### mode_operator

    mode_operator(mode, block)
    mode_operator(modes::ModeDecomposition, blocks)

The operator on the whole space with this block, and zero on the other modes. The second form takes one block for each mode.

### projector

The orthogonal projection onto the mode.

### real_bases

The real basis of each repetition. Operators of the class map its span to itself, and no smaller subspace exists.

### ModeDecomposition

    ModeDecomposition(group)

The modes of a symmetry group, as a list of `Mode`.

It works for every `SymmetryGroup`, also for your own `FiniteMatrixGroup`. The order of the modes depends only on the group: small
pieces first, and pieces on which the generators have large traces first. The bases inside a mode are not unique.

```jldoctest
julia> using NuGA.Symmetry

julia> [(Int(m.type), irrep_dimension(m), multiplicity(m)) for m in ModeDecomposition(cyclic_channel_shift(3))]
2-element Vector{Tuple{Int64, Int64, Int64}}:
 (1, 1, 1)
 (2, 2, 1)
```

### components

The terms of Theorem 1, for `schur_prediction`.

### blocks

The transfer `block` of each mode, for the nearest operator of the class.

### defect

The largest entry of a matrix minus its nearest operator of the class, relative to the largest entry of the matrix.

## src/symmetry/operators.jl

Operators of the symmetry classes, and the distance of an operator from a class.

### project

    project(A, group)

The operator nearest to A that commutes with a symmetry group: its `average`.

### rho

    rho(A, group)

The relative distance `|A − average(A)|/|A|` of an operator from those that commute with the group, a number in [0, 1].

### nested_residual

    nested_residual(A, smaller, larger)

For a group and a subgroup of it: the squared distances of A from the class of the smaller group and of the larger group, and the squared
distance between the two projections. By Theorem 2 `to_large = to_small + between`; `pythagoras_defect` is the error of this.

### complex_linear_part

The part `½(A − JAJ)` of A that commutes with a complex structure J.

### conjugate_linear_part

The part `½(A + JAJ)` of A that anticommutes with a complex structure J.

### rho_j

The relative size `|AJ − JA|/(2|A|)` of the part of A that anticommutes with J.

### CirculantOperator

    CirculantOperator(first_column)

A balanced operator on n phasors: the matrix `Z_ij = c_{(i−j) mod n}`. The balanced sets are its eigenvectors, and `eigenvalues[k+1]` is the
gain of the sequence k. An operator is applied as a function: `Z(u)`.

### random_circulant

    random_circulant([rng], n; reciprocal = false)

A `CirculantOperator` with random complex entries. It is symmetric if `reciprocal` is true.

### apply_via_sequences

The product `Z u` computed in sequence components, `S diag(λ) Sᴴ u` (Proposition 3.1).

### apply_via_balanced_sets

The product `Z u` computed as the sum of the responses to the balanced sets of u.

### draft_route

    draft_route(Z, u)

A counterexample from the C# library: balanced sets weighted by the phasors of the *phases* give `diag(λ) u` and not `Z u`.

### is_reciprocal

True if the matrix is symmetric, relative to its norm.

### reciprocity_gap

The largest `|λ_k − λ_{n−k}|`, which is zero for a reciprocal operator (Theorem 9d).

### ConvolutionOperator

    ConvolutionOperator(taps)

The periodic convolution `y(t) = Σ_s h(s) x(t − s)` of a `T × N` signal with real matrices, given as a `T × N × N` array. Use it as a function:
`h(x)`.

If the matrices commute with a group Γ of the channels, these are all operators that commute with Γ and with the time shifts (Theorem 3).

### convolution_from_circulant_kernel

    convolution_from_circulant_kernel(kernel)

The balanced convolution whose tap s is the circulant matrix with the first column `kernel[:, s+1]`, for an `n × T` matrix.

### random_equivariant_convolution

    random_equivariant_convolution([rng], channel_group, T)

A `ConvolutionOperator` with random taps that commute with a channel group.

### transfer_matrices

The matrices `Ĥ(m) = Σ h(s) exp(−2πi m s / T)` of all harmonics, a `T × N × N` array.

### transfer_surface

    transfer_surface(h)

The gains `H[k+1, m+1] = s_kᴴ Ĥ(m) s_k` of a convolution with circulant taps, an `N × T` matrix. The transforms of input and output are
related by `Y = H .* X` with `joint_dft`.

### signal_matrix

    signal_matrix(h)

The matrix of the convolution on signals written as the vector `vec(x')`. The block (t, t′) is `h(t − t′)`.

The matrix of the operator on `[real(z); imag(z)]`.

### hilbert

    hilbert(x)

The periodic Hilbert transform of a real signal, channel by channel: the harmonic m is multiplied by `−i sign(m)`, and the constant part and the
Nyquist frequency become zero.

### hilbert_matrix

    hilbert_matrix(T, N = 1)

The matrix of `hilbert` on signals written as `vec(x')`. Its square is `−zero_mean_projector`, and it commutes with every time-invariant
operator (Theorem 4).

### zero_mean_projector

The projector on the signals without constant part and Nyquist frequency.

### conjugate_part_on_zero_mean

    conjugate_part_on_zero_mean(A, T, N = 1)

The part `½(P A P + H A H)` of an operator on signals that anticommutes with the Hilbert transform. It is zero for time-invariant operators.

### RotatingFrameOperator

    RotatingFrameOperator(base_bin, a, b)

An operator on complex periodic signals `z(t) = x_α + i x_β` that is time-invariant in a rotating ("dq") frame. With `z_dq = exp(−iω₀t) z` it is
`z_dq -> a ∗ z_dq + b ∗ conj(z_dq)`, where ω₀ is the harmonic `base_bin`. These are the operators that commute with the twisted shifts (Theorem 5).
The harmonic m is coupled with its mirror image `2 base_bin − m` only. Use it as a function: `op(z)`.

### rotating_frame_from_dq_gains

The operator with constant gains on the d axis and the q axis of the rotating frame.

### rotating_frame_from_multipliers

The operator whose kernels have the given Fourier transforms (without a scale factor).

### mirror_bin

The harmonic `2 base_bin − m` that is coupled with the harmonic m.

### frequency_response

    frequency_response(op, m)

The gain from the harmonic m to itself, and the gain from the conjugate of the harmonic m to its mirror image.

### pair_rho

The relative size `|B|/√(|A|² + |B|²)` of the conjugate part for the harmonic m.

### augmented_block

The matrix `[A(ν) B(ν); conj(B(−ν)) conj(A(−ν))]` of the harmonic ν in the rotating frame (Theorem 20).

### min_augmented_hermitian_eigenvalue

The smallest eigenvalue of the Hermitian parts of all `augmented_block` matrices, which is that of the symmetric part of the operator.

### twisted_shift

The twisted shift by s samples in real form, which commutes with the operator.

### transposed_line

    transposed_line(n, self_terms, mutual_terms)

The impedance matrix of c transposed circuits with n phases each, circuit after circuit. The block (a, b) has `self_terms[a, b]` on its diagonal
and `mutual_terms[a, b]` elsewhere.

### sequence_domain

The matrix in sequence components, `(I ⊗ S)ᴴ Z (I ⊗ S)`.

### sequence_networks

The c × c network matrix of every sequence, a vector of n matrices (Proposition 12.1).

### from_sequence_networks

The impedance matrix of the network matrices of `sequence_networks`, without coupling between sequences.

### off_sequence_coupling

The norm of the coupling between different sequences. It is zero if every n × n block is circulant.

### predicted_networks

The network of the zero sequence, `self + (n − 1) mutual`, and that of all other sequences, `self − mutual`.

### parseval_defect

The error of `|x|² = Σ |X(k, m)|²` for the `joint_dft` (Theorem 9a).

### real_pairing_defect

The largest `|X(−k, −m) − conj(X(k, m))|`, which is zero for the spectrum of a real signal (Theorem 9b).

### is_self_conjugate_sequence

True for the sequences that are real: k = 0 and, for even n, k = n/2.

## src/symmetry/passivity.jl

Passivity, gain and stability (Theorems 19 to 21).

### symmetric_part

The symmetric part `½(A + Aᵀ)`.

### min_symmetric_eigenvalue

The passivity margin: the smallest eigenvalue of the symmetric part. It is negative if A is not passive.

### gain

The gain of an operator: its largest singular value.

### certify_passivity

    certify_passivity(A, group)

Passivity of A from its projection on a symmetry class (Theorem 19c): the smallest eigenvalue of the symmetric part of A is at least
`margin − residual`. The result is a named tuple:

- `margin`: the passivity margin of the projection, `residual`: the gain of the rest, `frobenius_residual`: the norm of the rest,
- `lower_bound = margin − residual`,
- `certified`: A is strictly passive, `frobenius_certified`: the same with the norm, which is faster to compute.

### operator_from_surface

    operator_from_surface(H)

The matrix on signals `vec(x')` of the balanced convolution with the transfer surface `H[k+1, m+1]`. It is passive exactly if the real part of H is
nowhere negative (Theorem 19a).

### min_real_part

The smallest real part of a transfer surface.

### symmetrize_surface

The surface `½(H + conj(H(−k, −m)))` of a real operator.

### MemorylessPassivity

    MemorylessPassivity(M)

A real 2 × 2 matrix as `r I + s J` plus a conjugate linear part of size |b|. It is passive exactly if `r ≥ |b|` (Theorem 20b), and then the share
`rho_j` of the conjugate part is at most `PASSIVE_RHO_BOUND = 1/√2`.

### PASSIVE_RHO_BOUND

The largest share of the conjugate part of a passive 2 × 2 matrix.

### BalancedStability

    BalancedStability(first_column)

The stability of `x' = A x` for a circulant matrix A, one test for each sequence (Theorem 21). A perturbation Δ with a gain below `margin`, balanced
or not, leaves the system stable. The fields are `loop::CirculantOperator`, `sequence_eigenvalues` and `margin`.

### is_stable

True if all eigenvalues of the balanced system have a negative real part.

### certifies

True if the gain of a perturbation is below the stability margin.

### spectral_abscissa

The largest real part of the eigenvalues of the perturbed matrix.

## src/symmetry/polarization.jl

Polarization: every Fourier coefficient of a vector signal is a pair of circles that turn in opposite senses.

### is_isotropic

    is_isotropic(w; tolerance = 1e-12)

True if `Σ wᵢ² = 0` (without conjugation), that is, if `Re(w exp(iθ))` is a circle.

### sequence_self_product

The sum of the squares of a balanced set s_k: 1 if 2k is a multiple of n, and 0 otherwise (Theorem 10).

### radius_spread

The largest minus the smallest length of `Re(w exp(iθ))` over equally spaced angles. It is zero for a circle.

### CircularComponent

    CircularComponent

One of the two circles of a coefficient: `coefficient · e₊` or `coefficient · e₋` in the oriented plane (p, q).

### isotropic_vector

The unit vector `e₊ = (p + iq)/√2` or `e₋ = (p − iq)/√2` of a component.

### phasor

    phasor(component)

The complex vector of a component.

    phasor(x, m)

The amplitude phasor `(2/T) Σ x(t) exp(−2πi m t / T)` of the harmonic m, so that `x(t) = Σ Re(phasor(x, m) exp(2πi m t / T))`.

### circle_radius

The radius of the circle of a component.

### rotation_sense

The sense of rotation: +1 from p to q (for e₋), and −1 from p to −q (for e₊).

### evaluate

The point `Re(c e± exp(iθ))` of the circle.

### PolarizationResult

    PolarizationResult

The two circles `plus` and `minus` of a coefficient, whether the ellipse is a line (`is_linear`), and the part of the coefficient outside the plane
(`out_of_plane_residual`), which is zero in the coefficient's own plane.

### semi_major

The larger semi-axis of the ellipse.

### semi_minor

The smaller semi-axis of the ellipse.

### energy

    energy(result)

The sum of the squared coefficients of a `PolarizationResult`, or the energy `|x|²` of a `PolarizedHarmonicSpectrum`.

### reconstruct

    reconstruct(result)

The coefficient of a `PolarizationResult`, or the signal of a `PolarizedHarmonicSpectrum`.

### polarization

    polarization(z)
    polarization(z, p, q)

The circles of a complex vector as a `PolarizationResult`. The first form uses the plane of `real(z)` and `imag(z)`, oriented from the
first to the second; it is exact but not linear in z. The second form uses a given oriented orthonormal pair (p, q) and is linear in z.

### SpectrumComponent

    SpectrumComponent

One component `Re(w exp(2πi m t / T))` of a `PolarizedHarmonicSpectrum`: the number `harmonic`, the sequence `piece` (−1 for the constant part
and the Nyquist frequency), the vector `phasor`, and the `circle`, which is `nothing` for an oscillation on a line.

### component_size

The radius of the circle of a component, or half the length of its line.

### sequence_plane

The oriented orthonormal pair `√2 real(s_k), √2 imag(s_k)` of the plane of the sequences (k, n − k), for 0 < k < n/2.

### PolarizedHarmonicSpectrum

    PolarizedHarmonicSpectrum(x; mode = :symmetry_fixed)

The components of a real periodic `T × n` signal in time, channels and geometry. Every step keeps the energy.

With the mode `:symmetry_fixed` every harmonic is split into its n sequences: the pair (k, n − k) is a pair of circles in one plane, and the zero and
alternating sequences are lines (Theorem 10). This is linear in x. With `:signal_adaptive` every harmonic is split in the plane of its own ellipse.

## src/symmetry/steered.jl

Steered (rotor) convolutions (T_h x)(t) = Σ |x(τ)| Φ(x̂(τ)) h(t − τ) (Theorems 16 to 18).

### minimal_rotor

    minimal_rotor(u)

The rotation in the plane of e₁ and the unit vector u that takes e₁ to u. For `u = −e₁`, where the plane is not unique, it is the half-turn in the
plane of e₁ and e₂.

### cayley_dickson_product

    cayley_dickson_product(a, b)

The product in ℝ, ℂ, ℍ, 𝕆, … for vectors of length 2ᵏ, where e₁ is the number 1.

### linear_steering_exists

True for the sizes 1, 2, 4 and 8, for which a linear steering field exists (theorem of Hurwitz).

### left_multiplication

The matrix of `v -> u v` in ℝ, ℂ, ℍ or 𝕆. For a unit vector u it is a rotation that takes e₁ to u.

### random_rotation

A random rotation matrix with the uniform (Haar) distribution: `random_rotation([rng], n)`.

### stabilizer_factor

The rotation `Φ(u)⁻¹ g⁻¹ Φ(g u)`, which keeps e₁, for a steering field Φ, a rotation g and a unit vector u.

### SteeredConvolution

    SteeredConvolution(kernel, steering = minimal_rotor)

The convolution `Σ_τ |x(τ)| Φ(x̂(τ)) h(t − τ)` of a periodic `T × N` signal with a `T × N` kernel h and a steering field Φ. The default is the rotor
convolution of Dalal. Use it as a function: `op(x)`.

### aligned_kernel

The component of the kernel along e₁, which is the scalar kernel of the linear part.

### perpendicular_kernel

The kernel without its component along e₁.

### linear_part

The convolution of every channel with the aligned kernel: the part of the operator that commutes with all rotations (Theorem 18).

### nonlinear_part

The rest of the operator, the convolution with the perpendicular kernel. Both parts add up to the operator (Theorem 16b).

### haar_average

    haar_average([rng], op, x, samples)

The mean of `g⁻¹ T[g x]` over random rotations g. It converges to `linear_part` with the rate `1/√samples`.

### wiener_kernel

    wiener_kernel(op)

The best linear approximation of the minimal rotor convolution for white Gaussian input: the matrices `h₁ I + h⊥ e₁ᵀ/(N − 1) − e₁ h⊥ᵀ`, a `T × N × N` array.

## src/symmetry/time_frequency.jl

Time-frequency analysis of vector signals.

### ChannelUniformAnalysis

    ChannelUniformAnalysis(name, T, map)

A linear map that is applied to every channel of a `T × N` signal. `map` takes and returns a matrix and acts on its columns. Use it as a function:
`W(x)`. See `stft` and `analytic_analysis`.

### commutation_defect

The largest entry of `W(g x) − g W(x)` for a matrix g on the channels. It is zero up to rounding.

### stft

    stft(window, hop, T; circular = true)

The short-time Fourier transform with unitary transforms of the windowed frames. The coefficient of the frame f and the bin m (both from 0) is in the
row `f L + m + 1`. With `circular` the frames wrap around the end of the signal; otherwise only the frames that fit are used.

### analytic_analysis

The map to the analytic signal, see `analytic_signal`, as a `ChannelUniformAnalysis`.

### circular_stft_frame_bounds

    circular_stft_frame_bounds(window, hop, T) -> (A, B)

The numbers with `A|x|² ≤ |STFT x|² ≤ B|x|²`. They are equal for a periodic Hann window with the hop L/4.

### periodic_hann

The periodic Hann window `sin²(πn/L)`.

### sequence_projectors

The projectors `s_k s_kᴴ` on the n sequences, a vector of matrices.

### piece_energies

    piece_energies(analysis, projectors)

The energy of every piece (row) in every coefficient (column) of a transform with the channels as columns.

### analytic_signal

    analytic_signal(x)

The signal `x + i H x` with the Hilbert transform H along time. The constant part and the Nyquist frequency are kept once, so its real part is x.

### instantaneous_polarization

The `polarization` of the analytic signal at the sample with the index t.

### semi_axes

    semi_axes(w)

The semi-axes `(major, minor)` of the ellipse `Re(w exp(iφ))` of a complex vector.

### major_axis

The unit vector of the major axis of the ellipse `Re(w exp(iφ))`, up to the sign.

### instantaneous_symmetrical_components

The sequence components of every sample of a `T × n` analytic signal, a `T × n` matrix.

### major_axis_turns

    major_axis_turns(z, p, q; step = 4)

The number of turns of the major axis over the record of a `T × n` analytic signal, in the oriented plane (p, q), from the slope of a fitted line.

## src/symmetry/transforms.jl

Transforms of the cyclic symmetries: sequence components, Clarke components, joint and analytic transforms.

### dft_matrix

The unitary matrix of the discrete Fourier transform, with the entries `exp(−2πi m t / L)/√L`.

### dft

    dft(x)

The unitary Fourier transform along time, for a vector or for every column of a matrix.

### idft

The inverse of `dft`.

### SequenceTransform

    SequenceTransform(n)

Symmetrical components of n phases. The columns of `matrix` are the balanced sets `s_k = (α^{ik})ᵢ/√n` with `α = exp(2πi/n)`, for
k = 0 … n − 1. They are the eigenvectors of every balanced (circulant) operator.

### balanced_set

The balanced set `s_k` of the sequence k (modulo n), a unit vector.

### analyze

    analyze(transform, u)

The components of a phasor vector: `Sᴴ u` for a `SequenceTransform` or a `SparseSequenceRealization`, and `C u` for a
`ClarkeTransform`. The columns of a matrix are transformed one by one.

### synthesize

The phasor vector `S q` of sequence components.

### sequence_component

The part of u in the sequence k.

### fortescue_analysis_matrix

The classical analysis matrix of Fortescue, `α^{ik}/n = S/√n`.

### positive_sequence_bin

    positive_sequence_bin(n, order = :abc)

The number k of the positive sequence: n − 1 if phase b lags phase a (`:abc`), and 1 for the order `:acb`.

### sequence_label

    sequence_label(n, k, order = :abc)

The usual name of the sequence k: `:zero`, `:positive`, `:negative`, `:alternating` (k = n/2) or `:higher`.

### ClarkeTransform

    ClarkeTransform(n)

The generalised Clarke matrix: a real orthogonal matrix with the rows zero sequence, cos₁, sin₁, cos₂, sin₂, …, and for even n the
alternating sequence.

### plane_outermorphism

    plane_outermorphism(c::ClarkeTransform, pairs = 1:c.pair_count)

The reduced transform from the n channels to the planes of some sequence pairs k.

It is an `Outermorphism` between Euclidean spaces with the two rows cosₖ, sinₖ for each pair, so it also maps bivectors, such as the
voltage-current bivector u ∧ i. The rows are orthonormal. The components it leaves out are lost.

### PlaneTransfer

    PlaneTransfer

A 2 × 2 block of `plane_transfers`: the map from the Clarke plane `pair` to the phasor plane of a sequence.

### SparseSequenceRealization

    SparseSequenceRealization(n)

The sequence components computed as a real Clarke transform and a sparse matrix with the entries 0, ±1 and ±1/√2 (Theorem 8):
`q₀ = Z₀`, `q_k = (Z_c − iZ_s)/√2` and `q_{n−k} = (Z_c + iZ_s)/√2`. `complex_transfer` is the sparse matrix and `transfer_matrix` its
real form.

### plane_transfers

    plane_transfers(realization)

For every pair k, the `PlaneTransfer` into the sequence k, which reverses the orientation, and into n − k, which keeps it.

### joint_dft

    joint_dft(x)

The unitary transform `X[k+1, m+1]` of a real `T × n` signal over sequences k and harmonics m (Theorem 3), an `n × T` matrix.

### inverse_joint_dft

    inverse_joint_dft(X)

The real `T × n` signal of a spectrum with `X(−k, −m) = conj(X(k, m))`. An imaginary part is dropped.

### harmonic_count

The number of positive harmonics of a signal of period T without the constant part and the Nyquist frequency.

### analytic_map

    analytic_map(x)

The phasors of the harmonics 1, 2, … of a `T × n` signal, as rows. For signals without constant part and Nyquist frequency
`√(T/2) |analytic_map(x)| = |x|` (Corollary 4.1).

### inverse_analytic_map

The real signal of period T of the phasors of `analytic_map`.

## Other names

- `COMPLEX` = `COMPLEX`
- `QUATERNIONIC` = `QUATERNIONIC`
- `REAL` = `REAL`
