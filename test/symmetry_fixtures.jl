using NuGA.Symmetry
using NuGA.Algebra: dimension

const DFT_NAMES = (:one, :minus_one, :minus_j, :j)

plain(c::CircularComponent) = plain((c.coefficient, c.is_plus, c.p, c.q, circle_radius(c), rotation_sense(c), evaluate(c, 0.7)))
plain(r::PolarizationResult) = plain((r.plus, r.minus, r.is_linear, r.out_of_plane_residual, semi_major(r), semi_minor(r), energy(r), reconstruct(r)))
plain(s::PolarizedHarmonicSpectrum) =
    plain((energy(s), reconstruct(s), [(c.harmonic, c.piece, c.phasor, component_size(c)) for c in s.components]))
plain(p::PlaneTransfer) = plain((p.sequence, p.pair, p.block, p.orientation_preserving, p.weight))
plain(x::NamedTuple) = plain(Tuple(x))
plain(p::Pair{PhasorRung}) = [p.first.class_dimension, p.second]

# Average, distance, number of generators and dimension of the commutant of a group, on the leading block of a random matrix
function group_results(make, with_commutant)
    return function (c)
        g = make(c)
        a = c.big[1:dimension(g), 1:dimension(g)]
        return (dimension(g), average(g, a), rho(a, g), length(generators(g)), (with_commutant ? (commutant_dimension(g),) : ())...)
    end
end
block(c, n) = c.big[1:n, 1:n]

const SYMMETRY_OPERATIONS = Dict{String,Function}(
    # groups
    "cyclic" => group_results(c -> cyclic_channel_shift(c.n), true),
    "phase_shift" => group_results(c -> cyclic_phase_shift(c.n), true),
    "quarter_turn" => group_results(c -> quarter_turn(c.n), false),
    "conjugation" => group_results(c -> phasor_conjugation(c.n), false),
    "balanced" => group_results(c -> cyclic_phase_shift_with_quarter_turn(c.n), false),
    "balanced_real" => group_results(c -> cyclic_phase_shift_with_quarter_turn_and_conjugation(c.n), false),
    "rotation" => group_results(c -> special_orthogonal(c.n), true),
    "torus" => group_results(c -> tops_torus(c.n ÷ 2), true),
    "time_shift" => group_results(c -> time_shift(3, 2), true),
    "twisted" => group_results(c -> twisted_time_shift(4, 1), true),
    "channel_and_time" => group_results(c -> channel_and_time(cyclic_channel_shift(3), 2), true),
    "dihedral" => group_results(c -> dihedral(c.n), true),
    "dihedral_phase" => group_results(c -> dihedral_phase_shift_with_quarter_turn(c.n), false),
    "circuits" => group_results(c -> dihedral_on_circuits(3, 2; include_circuit_swaps = true), false),
    "circuits_3" => group_results(c -> dihedral_on_circuits(3, 3; include_reversal = false, include_circuit_swaps = true), false),
    "su2" => group_results(c -> special_unitary(2), true),
    "u2" => group_results(c -> unitary(1), true),
    "character" => c -> (length(cyclic_channel_shift(c.n)), character_prediction(cyclic_channel_shift(c.n)), length(dihedral(c.n))),
    "matrices" => c -> (quarter_turn_matrix(2), conjugation_matrix(2), cyclic_shift_matrix(c.n), reversal_matrix(c.n), twisted_shift_matrix(5, 2, 3),
                        plain_shift_on_complex_signal(4, 1), to_realified(c.z), from_realified(to_realified(c.z))),
    # transforms
    "dft" => c -> (dft_matrix(c.n), dft(c.x), idft(c.x)),
    "sequence" => c -> (s = SequenceTransform(c.n); (s.matrix, balanced_set(s, -1), analyze(s, c.z), synthesize(s, c.z), sequence_component(s, c.z, 1), fortescue_analysis_matrix(s))),
    "labels" => c -> [findfirst(==(sequence_label(c.n, k, o)), (:zero, :positive, :negative, :alternating, :higher)) - 1 for k in 0:c.n-1 for o in (:abc, :acb)],
    "clarke" => c -> (ClarkeTransform(c.n).matrix, analyze(ClarkeTransform(c.n), c.z)),
    "sparse" => c -> (s = SparseSequenceRealization(c.n); (s.complex_transfer, analyze(s, c.z), plane_transfers(s))),
    "joint_dft" => c -> (joint_dft(c.x), inverse_joint_dft(joint_dft(c.x))),
    "phasors" => c -> (harmonic_count(c.t), phasor(c.x, 2), analytic_map(c.x), inverse_analytic_map(analytic_map(c.x), c.t)),
    "cartan" => function (c)
        s = DftCartanStructure(c.t)
        return (s.hartley, s.logarithm, s.alternative_logarithm, [eigenvalue_projector(s, e) for e in DFT_NAMES], [multiplicity(s, e) for e in DFT_NAMES], eigenblade(s, :j),
                dft_generator(s), fractional_power(s, 0.3), fractional_power(s, 0.3, true), real_fractional_path(s, 1.0), predicted_commutant_dimension(s),
                spin_lift_period(s), predicted_spin_lift_period(c.t), spin_lift_scalar_part(s))
    end,
    "rotor" => c -> (RealifiedDftRotor(c.n).matrix, eigenvalue_multiplicities(RealifiedDftRotor(c.n)), predicted_dft_multiplicities(c.n)),
    "spin_lift" => c -> (s = SpinLift(dft_generator(DftCartanStructure(3))); (s.spinor, s.rotation, embed(s, 0.0:5.0), vector_action_error(s) < 1e-10, spinor_period(s), spinor_scalar_part(s))),
    # operators
    "nested" => c -> collect(nested_residual(block(c, 2c.n), cyclic_phase_shift(c.n), cyclic_phase_shift_with_quarter_turn(c.n)))[1:3],
    "linear_parts" => c -> (a = block(c, 4); j = quarter_turn_matrix(2); (complex_linear_part(a, j), conjugate_linear_part(a, j), rho_j(a, j))),
    "circulant" => c -> (z = CirculantOperator(c.z2); (z.matrix, z.eigenvalues, z(c.z), apply_via_sequences(z, c.z), apply_via_balanced_sets(z, c.z), draft_route(z, c.z), is_reciprocal(z), reciprocity_gap(z))),
    "convolution" => c -> (h = ConvolutionOperator(c.taps); (h(c.x), transfer_matrices(h), signal_matrix(h))),
    "circulant_kernel" => c -> (h = convolution_from_circulant_kernel(c.kernel); (h.taps, h(c.x), transfer_surface(h))),
    "hilbert" => c -> (hilbert(c.x), hilbert_matrix(c.t, 2), zero_mean_projector(c.t), conjugate_part_on_zero_mean(block(c, c.t), c.t)),
    "rotating_frame" => c -> (f = RotatingFrameOperator(2, c.ka, c.kb); (f(c.ka), signal_matrix(f), mirror_bin(f, 1), frequency_response(f, 3), pair_rho(f, 3), augmented_block(f, 1),
                                                                         min_augmented_hermitian_eigenvalue(f), is_passive(f), twisted_shift(f, 2))),
    "dq" => c -> (f = rotating_frame_from_dq_gains(c.t, 1, 2.0, 0.5); (signal_matrix(f), signal_matrix(rotating_frame_from_multipliers(1, c.ka, c.kb)), is_passive(f))),
    "networks" => c -> (z = transposed_line(c.n, c.zs, c.zm); q = sequence_networks(z, c.n);
                        (z, sequence_domain(z, c.n), q, from_sequence_networks(q), off_sequence_coupling(block(c, 2c.n), c.n), predicted_networks(c.n, c.zs, c.zm))),
    "invariants" => c -> (parseval_defect(c.x) < 1e-10, real_pairing_defect(joint_dft(c.x)) < 1e-12, [is_self_conjugate_sequence(c.n, k) for k in 0:c.n-1]),
    # commutants
    "commutant" => c -> (project_onto_basis(block(c, c.n), commutant_basis(cyclic_channel_shift(c.n))), Int(classify_irreducible(special_orthogonal(c.n)))),
    "predictions" => c -> [schur_prediction(d) for d in (cyclic_decomposition(c.n, 2), quarter_turn_decomposition(c.n), cyclic_with_quarter_turn_decomposition(c.n),
                                                        cyclic_with_quarter_turn_and_conjugation_decomposition(c.n), special_orthogonal_decomposition(c.n), torus_decomposition(c.n),
                                                        dihedral_decomposition(c.n, 2), dihedral_circuit_decomposition(c.n, 2), su2_decomposition(2))],
    "transfer_blocks" => c -> (b = transfer_blocks(average(dihedral_on_copies(c.n, 2), block(c, 2c.n)), c.n, 2); (b, from_transfer_blocks(b, c.n))),
    "quaternions" => c -> (operator_to_quaternion(block(c, 4)), operator_from_quaternion([1.0, 2.0, -0.5, 0.3]), passband_generators(5), predicted_time_invariant_class_dimension(5)),
    "rungs" => c -> [classify(block(c, 2c.n)); classify(block(c, 2c.n), dihedral_rungs(c.n)); classify(block(c, 12), circuit_rungs(3, 2))],
    "model" => c -> (m = cyclic_periodic_model(3, 2); a = block(c, 6); (nearest_filter(m, a), rho(m, a), is_filter(m, nearest_filter(m, a)), is_filter(m, a), dimension(m.filters))),
    # passivity
    "certificate" => c -> certify_passivity(0.1 * block(c, c.n) + 2I, cyclic_channel_shift(c.n)),
    "surface" => c -> (h = transfer_surface(convolution_from_circulant_kernel(c.kernel)); (operator_from_surface(h), min_real_part(h), symmetrize_surface(complex.(c.kernel, c.kernel .^ 2)))),
    "memoryless" => c -> (m = MemorylessPassivity(block(c, 2)); (m.r, m.s, m.conjugate_magnitude, is_passive(m), rho_j(m))),
    "stability" => c -> (b = BalancedStability([-5.0; c.z2[2:end]]); a = 0.1 * block(c, c.n); (b.margin, is_stable(b), certifies(b, a), spectral_abscissa(b, a))),
    # polarization
    "polarization" => c -> (polarization(c.z), polarization(real(c.z) * (1 + 2im)), polarization(c.z, NuGA.eye(c.n)[:, 2], NuGA.eye(c.n)[:, 1])),
    "isotropy" => c -> (is_isotropic(c.z), is_isotropic(balanced_set(SequenceTransform(c.n), 1)), sequence_self_product(c.n, 2), radius_spread(c.z)),
    "spectrum_fixed" => c -> PolarizedHarmonicSpectrum(c.x),
    "spectrum_adaptive" => c -> PolarizedHarmonicSpectrum(c.x; mode = :signal_adaptive),
    # steered convolutions
    "steered" => c -> (s = SteeredConvolution(c.h); (s(c.x), linear_part(s, c.x), nonlinear_part(s, c.x), wiener_kernel(s))),
    "steering" => c -> (minimal_rotor(c.u), minimal_rotor(-NuGA.eye(c.n)[:, 1]), left_multiplication(1.0:8.0), cayley_dickson_product(c.big[1, 1:4], c.big[2, 1:4]), linear_steering_exists(c.n)),
    "steering_size" => c -> left_multiplication(c.u),
    # time and frequency
    "stft" => c -> [f(c.x) for f in (stft(periodic_hann(4), 2, c.t), stft(periodic_hann(4), 2, c.t; circular = false), analytic_analysis(c.t))],
    "frame_bounds" => c -> circular_stft_frame_bounds(periodic_hann(4), 2, c.t),
    "energies" => c -> piece_energies(c.x, sequence_projectors(c.n)),
    "axes" => c -> (z = analytic_signal(c.x); (semi_axes(c.z), major_axis(c.z) * major_axis(c.z)', instantaneous_symmetrical_components(z), instantaneous_polarization(z, 3))),
    "turns" => c -> major_axis_turns([k == 1 ? cos(0.05t) * cis(t) : k == 2 ? sin(0.05t) * cis(t) : 0im for t in 0:63, k in 1:c.n], NuGA.eye(c.n)[:, 1], NuGA.eye(c.n)[:, 2]),
)

function symmetry_case(inputs)
    n, t = inputs["n"], inputs["t"]
    x(name, size...) = reshape(Float64.(inputs[name]), size...)
    # The arrays are stored with the first index fastest.
    return (; n, t, x = x("x", t, n), h = x("h", t, n), u = x("u", n), kernel = x("kernel", n, t), taps = x("taps", t, n, n), big = x("big", 18, 18),
            z = complex.(x("zr", n), x("zi", n)), z2 = complex.(x("cr", n), x("ci", n)), ka = complex.(x("ar", t), x("ai", t)), kb = complex.(x("br", t), x("bi", t)),
            zs = complex.(x("sr", 2, 2), x("mr", 2, 2)), zm = complex.(x("mr", 2, 2), 0.5 * x("sr", 2, 2)))
end

@testset "Results of NuGApy: symmetry" begin
    replay("symmetry.toml", SYMMETRY_OPERATIONS, symmetry_case; tolerance = 1e-10)
end
