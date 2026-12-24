# The ladder of operator classes: less symmetry gives a larger class (Table 4 and Corollary 1.3).

"""
    LADDER_TABLE

The table of symmetries: named tuples with the symmetry, its class of operators, the transform, the transfer object and the source in the C#
documentation.
"""
const LADDER_TABLE = [
    (symmetry = "SO(N), N ≥ 3, with time shifts", operator_class = "Scalar filters",
     transform = "Fourier transform", transfer_object = "One real-coefficient filter", source = "Dalal; Cor. 1.1"),
    (symmetry = "SO(2)ᴹ (TOPs torus) + shifts", operator_class = "Per-plane complex filters",
     transform = "Per-plane FT", transfer_object = "M complex responses", source = "Dalal TOPs; Cor. 1.2"),
    (symmetry = "SU(2) on dual-polarization ℝ⁴ + shifts", operator_class = "Quaternion filters; time-invariant part complex scalar",
     transform = "FT per polarization pair", transfer_object = "One quaternion per frequency", source = "Thm 13"),
    (symmetry = "Dₙ × U(1)_J (one frequency)", operator_class = "Balanced reciprocal circuits",
     transform = "Generalized Clarke Cₙ", transfer_object = "⌊n/2⌋+1 complex gains, λₖ = λₙ₋ₖ", source = "Thm 12"),
    (symmetry = "Dₙ × U(1)_J on c circuits", operator_class = "Coupled reciprocal circuits",
     transform = "Cₙ per circuit", transfer_object = "c × c complex matrix per piece", source = "Thm 12, Prop. 12.1"),
    (symmetry = "ℤₙ × U(1)_J (one frequency)", operator_class = "Balanced circuits",
     transform = "DFT over phases (Thm 8 sparse form)", transfer_object = "n complex sequence gains", source = "Cor. 1.3"),
    (symmetry = "ℤₙ only (one frequency)", operator_class = "Balanced, widely linear",
     transform = "Modal projectors + J-split", transfer_object = "Complex gains + conjugate k → −k blocks", source = "Montoya–Eid; Cor. 1.3, Thm 2"),
    (symmetry = "ℤₙ × ℤ_T (periodic)", operator_class = "Balanced LTI periodic systems",
     transform = "2-D DFT", transfer_object = "Surface H(k, m)", source = "Thm 3; Thm 4"),
    (symmetry = "ℤₙ × twisted shifts at ω₀", operator_class = "Balanced rotating-frame systems",
     transform = "2-D DFT + mirror pairing", transfer_object = "2 × 2 widely linear blocks on (ω, 2ω₀ − ω)", source = "Thm 5; passivity Thm 20"),
    (symmetry = "ℤ_T₀ (period-T₀ shifts only)", operator_class = "LPTV systems",
     transform = "Harmonic transfer function", transfer_object = "Matrix of sidebands", source = "literature"),
    (symmetry = "None (time shifts only)", operator_class = "All LTI multichannel systems",
     transform = "FT + polarization split", transfer_object = "Full matrix Ĥ(ω)", source = "Thm 3; Thm 6"),
    (symmetry = "off the ladder", operator_class = "Steered (rotor) convolutions: nonlinear",
     transform = "none", transfer_object = "Linear part h₁ (Haar projection) + nonlinear part", source = "Thms 16–18"),
]

"""
    PhasorRung(name, group, class_dimension)

A step of the ladder on phasors ℝ²ⁿ: a symmetry group and the predicted dimension of its class.
"""
struct PhasorRung
    name::String
    group::SymmetryGroup
    class_dimension::Int
end

"""The steps with cyclic shifts, from one real gain for each sequence (dimension n) to all complex linear maps (2n²)."""
cyclic_rungs(n::Integer) = [
    PhasorRung("one real gain per sequence", cyclic_phase_shift_with_quarter_turn_and_conjugation(n), n),
    PhasorRung("balanced circuits", cyclic_phase_shift_with_quarter_turn(n), 2n),
    PhasorRung("balanced widely linear", cyclic_phase_shift(n), 4n),
    PhasorRung("complex-linear", quarter_turn(n), 2n^2),
]

"""The steps with cyclic shifts and the reversal of the phase order."""
dihedral_rungs(n::Integer) = [
    PhasorRung("balanced reciprocal circuits", dihedral_phase_shift_with_quarter_turn(n), 2 * (n ÷ 2 + 1)),
    PhasorRung("balanced reciprocal widely linear", dihedral_phase_shift(n), 4 * (n ÷ 2 + 1)),
]

"""The steps for several circuits with n phases each."""
function circuit_rungs(n::Integer, circuits::Integer)
    pieces = n ÷ 2 + 1
    identical = circuits == 2 ? [PhasorRung("identical transposed circuits (sum/difference modes)",
                                            dihedral_on_circuits(n, 2; include_circuit_swaps = true), 4pieces)] : PhasorRung[]
    return [identical;
            PhasorRung("transposed circuits (coupled reciprocal)", dihedral_on_circuits(n, circuits), 2circuits^2 * pieces);
            PhasorRung("untransposed balanced circuits", dihedral_on_circuits(n, circuits; include_reversal = false), 2circuits^2 * n)]
end

"""
    classify(A, rungs = cyclic_rungs(n))

The distance [`rho`](@ref) of an operator on phasors from the class of each step: a list of pairs `step => ρ`.
"""
function classify(a::AbstractMatrix{<:Real}, rungs = cyclic_rungs(size(a, 1) ÷ 2))
    iseven(size(a, 1)) || throw(DimensionMismatch("An operator on phasors has an even size."))
    return [r => rho(a, r.group) for r in rungs]
end

"""
    SymmetrySignalModel(symmetry, T, N)

A signal model given by one symmetry on `T × N` signals: the shifts are the generators of the symmetry and the filters are the operators that
commute with it, `filters::OperatorClass`. Use [`project`](@ref) and [`rho`](@ref) with `model.symmetry` for the nearest filter and the distance.
"""
struct SymmetrySignalModel{G<:SymmetryGroup}
    symmetry::G
    period::Int
    channels::Int
    filters::OperatorClass{G}
    function SymmetrySignalModel(symmetry::G, period::Integer, channels::Integer) where {G<:SymmetryGroup}
        dimension(symmetry) == period * channels || throw(DimensionMismatch("The symmetry must act on the space of T × N signals."))
        return new{G}(symmetry, period, channels, OperatorClass(symmetry))
    end
end

"""
    cyclic_periodic_model(N, T)

The model of balanced periodic signals with N channels. Its Fourier transform is [`joint_dft`](@ref), and the response of a filter is
[`transfer_surface`](@ref).
"""
cyclic_periodic_model(channels::Integer, period::Integer) =
    SymmetrySignalModel(channel_and_time(cyclic_channel_shift(channels), period), period, channels)

"""True if an operator is a filter of the model, that is, commutes with its symmetry."""
is_filter(m::SymmetrySignalModel, a::AbstractMatrix{<:Real}; tolerance::Real = 1e-10) = is_member(m.filters, a; tolerance)
"""The filter of the model that is nearest to an operator."""
nearest_filter(m::SymmetrySignalModel, a::AbstractMatrix{<:Real}) = average(m.symmetry, a)
rho(m::SymmetrySignalModel, a::AbstractMatrix{<:Real}) = rho(a, m.symmetry)
"""A random filter of the model: `random_filter([rng], model)`."""
random_filter(rng::AbstractRNG, m::SymmetrySignalModel) = rand(rng, m.filters)
random_filter(m::SymmetrySignalModel) = random_filter(default_rng(), m)
