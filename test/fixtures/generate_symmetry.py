"""Writes symmetry.toml.

Usage: PYTHONPATH=<NuGApy>/src python generate_symmetry.py symmetry.toml
"""
import sys
from types import SimpleNamespace

import numpy as np
from common import run, write
import nuga.symmetry as S
from nuga.symmetry import (commutant, dihedral, dual_polarization, groups, ladder, operators, passivity, polarization, steered, time_frequency, transforms)

rng = np.random.default_rng(9)
E4 = [transforms.DftEigenvalue.ONE, transforms.DftEigenvalue.MINUS_ONE, transforms.DftEigenvalue.MINUS_J, transforms.DftEigenvalue.J]


def circle(c):
    return [c.coefficient, c.is_plus, c.p, c.q, c.radius, c.sense, c.evaluate(0.7)]


def pol(r):
    return [circle(r.plus), circle(r.minus), r.is_linear, r.out_of_plane_residual, r.semi_major, r.semi_minor, r.energy, r.reconstruct()]


def spectrum(s):
    return [s.energy, s.reconstruct(), [[c.harmonic, c.piece, c.phasor, c.size] for c in s.components]]


def average(make, square):
    """Average, distance and generators of a group on the leading block of a random matrix."""
    def f(c):
        g = make(c)
        a = c.big[:g.dimension, :g.dimension]
        return [g.dimension, g.average(a), operators.rho(a, g), len(g.generators)] + ([commutant.commutant_dimension(g)] if square else [])
    return f


def frame(c):
    return operators.RotatingFrameOperator(2, c.ka, c.kb)


OPERATIONS = {
    # groups
    "cyclic": average(lambda c: groups.cyclic_channel_shift(c.n), True),
    "phase_shift": average(lambda c: groups.cyclic_phase_shift(c.n), True),
    "quarter_turn": average(lambda c: groups.quarter_turn(c.n), False),
    "conjugation": average(lambda c: groups.phasor_conjugation(c.n), False),
    "balanced": average(lambda c: groups.cyclic_phase_shift_with_quarter_turn(c.n), False),
    "balanced_real": average(lambda c: groups.cyclic_phase_shift_with_quarter_turn_and_conjugation(c.n), False),
    "rotation": average(lambda c: groups.special_orthogonal(c.n), True),
    "torus": average(lambda c: groups.tops_torus(c.n // 2), True),
    "time_shift": average(lambda c: groups.time_shift(3, 2), True),
    "twisted": average(lambda c: groups.twisted_time_shift(4, 1), True),
    "channel_and_time": average(lambda c: groups.channel_and_time(groups.cyclic_channel_shift(3), 2), True),
    "dihedral": average(lambda c: dihedral.dihedral(c.n), True),
    "dihedral_phase": average(lambda c: dihedral.dihedral_phase_shift_with_quarter_turn(c.n), False),
    "circuits": average(lambda c: dihedral.dihedral_on_circuits(3, 2, True, True), False),
    "circuits_3": average(lambda c: dihedral.dihedral_on_circuits(3, 3, False, True), False),
    "su2": average(lambda c: dual_polarization.special_unitary(2), True),
    "u2": average(lambda c: dual_polarization.unitary(1), True),
    "character": lambda c: [groups.cyclic_channel_shift(c.n).order, groups.cyclic_channel_shift(c.n).character_prediction(), dihedral.dihedral(c.n).order],
    "matrices": lambda c: [groups.quarter_turn_matrix(2), groups.conjugation_matrix(2), groups.cyclic_shift_matrix(c.n), groups.reversal_matrix(c.n), groups.twisted_shift_matrix(5, 2, 3), groups.plain_shift_on_complex_signal(4, 1), groups.to_realified(c.z), groups.from_realified(groups.to_realified(c.z))],
    # transforms
    "dft": lambda c: [transforms.dft_matrix(c.n), transforms.dft(c.x), transforms.idft(c.x)],
    "sequence": lambda c: (lambda s: [s.matrix, s.balanced_set(-1), s.analyze(c.z), s.synthesize(c.z), s.component(c.z, 1), s.fortescue_analysis_matrix()])(transforms.SequenceTransform(c.n)),
    "labels": lambda c: [["zero", "positive", "negative", "alternating", "higher"].index(transforms.SequenceTransform.label(c.n, k, o).value) for k in range(c.n) for o in transforms.PhaseOrder],
    "clarke": lambda c: [transforms.ClarkeTransform(c.n).matrix, transforms.ClarkeTransform(c.n).analyze(c.z)],
    "sparse": lambda c: (lambda s: [s.complex_transfer, s.analyze(c.z), [[p.sequence, p.pair, p.block, p.orientation_preserving, p.weight] for p in s.plane_transfers()]])(transforms.SparseSequenceRealization(c.n)),
    "joint_dft": lambda c: [transforms.joint_dft(c.x), transforms.inverse_joint_dft(transforms.joint_dft(c.x))],
    "phasors": lambda c: [transforms.harmonic_count(c.t), transforms.phasor(c.x, 2), transforms.analytic_map(c.x), transforms.inverse_analytic_map(transforms.analytic_map(c.x), c.t)],
    "cartan": lambda c: (lambda s: [s.hartley, s.logarithm, s.alternative_logarithm, [s.projector(e) for e in E4], [s.multiplicity(e) for e in E4], s.eigenblade(E4[3]), s.generator, s.fractional_power(0.3), s.fractional_power(0.3, True), s.real_fractional_path(1.0), s.predicted_commutant_dimension, s.spin_lift_period, s.predicted_spin_lift_period(c.t), s.spin_lift_scalar_part])(transforms.DftCartanStructure(c.t)),
    "rotor": lambda c: (lambda r: [r.matrix, list(r.eigenvalue_multiplicities()), list(transforms.DftMultiplicities.predicted(c.n))])(transforms.RealifiedDftRotor(c.n)),
    "spin_lift": lambda c: (lambda s: [s.spinor, s.rotation, s.embed(np.arange(6.0)), s.vector_action_error() < 1e-10, s.period(), s.scalar_part])(transforms.SpinLift(transforms.DftCartanStructure(3).generator)),
    # operators
    "nested": lambda c: (lambda r: [r.to_small, r.to_large, r.between])(operators.nested_residual(c.big[:2 * c.n, :2 * c.n], groups.cyclic_phase_shift(c.n), groups.cyclic_phase_shift_with_quarter_turn(c.n))),
    "linear_parts": lambda c: (lambda a, j: [operators.complex_linear_part(a, j), operators.conjugate_linear_part(a, j), operators.rho_j(a, j)])(c.big[:4, :4], groups.quarter_turn_matrix(2)),
    "circulant": lambda c: (lambda z: [z.matrix, z.eigenvalues, z.apply(c.z), z.apply_via_sequences(c.z), z.apply_via_balanced_sets(c.z), z.draft_route(c.z), z.is_reciprocal(), z.reciprocity_gap()])(operators.CirculantOperator(c.z2)),
    "convolution": lambda c: (lambda h: [h.apply(c.x), h.transfer_matrices().transpose(0, 1, 2), h.to_matrix()])(operators.ConvolutionOperator(c.taps)),
    "circulant_kernel": lambda c: (lambda h: [h.taps, h.apply(c.x), h.transfer_surface()])(operators.ConvolutionOperator.from_circulant_kernel(c.kernel)),
    "hilbert": lambda c: [operators.hilbert(c.x), operators.hilbert_matrix(c.t, 2), operators.zero_mean_projector(c.t), operators.conjugate_part_on_zero_mean(c.big[:c.t, :c.t], c.t)],
    "rotating_frame": lambda c: (lambda f: [f.apply(c.ka), f.to_real_matrix(), f.mirror_bin(1), list(f.frequency_response(3)), f.pair_rho(3), f.augmented_block(1), f.min_augmented_hermitian_eigenvalue(), f.is_passive(), f.twisted_shift(2)])(frame(c)),
    "dq": lambda c: [operators.RotatingFrameOperator.from_dq_gains(c.t, 1, 2.0, 0.5).to_real_matrix(), operators.RotatingFrameOperator.from_multipliers(1, c.ka, c.kb).to_real_matrix(), operators.RotatingFrameOperator.from_dq_gains(c.t, 1, 2.0, 0.5).is_passive()],
    "networks": lambda c: (lambda z: [z, operators.sequence_domain(z, c.n), list(operators.sequence_networks(z, c.n)), operators.from_sequence_networks(operators.sequence_networks(z, c.n)), operators.off_sequence_coupling(c.big[:2 * c.n, :2 * c.n], c.n), list(operators.predicted_networks(c.n, c.zs, c.zm))])(operators.transposed_line(c.n, c.zs, c.zm)),
    "invariants": lambda c: [operators.parseval_defect(c.x) < 1e-10, operators.real_pairing_defect(transforms.joint_dft(c.x)) < 1e-12, [operators.is_self_conjugate_sequence(c.n, k) for k in range(c.n)]],
    # commutants
    "commutant": lambda c: [commutant.project_onto_basis(c.big[:c.n, :c.n], commutant.commutant_basis(groups.cyclic_channel_shift(c.n))), int(commutant.classify_irreducible(groups.special_orthogonal(c.n)))],
    "predictions": lambda c: [commutant.schur_prediction(d) for d in (commutant.cyclic_decomposition(c.n, 2), commutant.quarter_turn_decomposition(c.n), commutant.cyclic_with_quarter_turn_decomposition(c.n), commutant.cyclic_with_quarter_turn_and_conjugation_decomposition(c.n), commutant.special_orthogonal_decomposition(c.n), commutant.torus_decomposition(c.n), dihedral.dihedral_decomposition(c.n, 2), dihedral.dihedral_circuit_decomposition(c.n, 2), dual_polarization.su2_decomposition(2))],
    "transfer_blocks": lambda c: (lambda b: [b, dihedral.from_transfer_blocks(b, c.n)])(dihedral.transfer_blocks(dihedral.dihedral_on_copies(c.n, 2).average(c.big[:2 * c.n, :2 * c.n]), c.n, 2)),
    # polarization of light
    "quaternions": lambda c: [dual_polarization.to_quaternion(c.big[:4, :4]), dual_polarization.from_quaternion([1.0, 2.0, -0.5, 0.3]), dual_polarization.passband_generators(5), dual_polarization.predicted_time_invariant_class_dimension(5)],
    "rungs": lambda c: [[r.class_dimension, x] for r, x in ladder.classify(c.big[:2 * c.n, :2 * c.n])] + [[r.class_dimension, operators.rho(c.big[:2 * c.n, :2 * c.n], r.group)] for r in ladder.dihedral_rungs(c.n)] + [[r.class_dimension, operators.rho(c.big[:12, :12], r.group)] for r in ladder.circuit_rungs(3, 2)],
    "model": lambda c: (lambda m: [m.nearest_filter(c.big[:6, :6]), m.rho(c.big[:6, :6]), m.is_filter(m.nearest_filter(c.big[:6, :6])), m.is_filter(c.big[:6, :6]), m.filters.dimension])(ladder.SymmetrySignalModel.cyclic_periodic(3, 2)),
    # passivity
    "certificate": lambda c: (lambda p: [p.margin, p.residual, p.frobenius_residual, p.lower_bound, p.certified, p.frobenius_certified])(passivity.certify_passivity(c.big[:c.n, :c.n] * 0.1 + 2 * np.eye(c.n), groups.cyclic_channel_shift(c.n))),
    "surface": lambda c: (lambda h: [passivity.operator_from_surface(h), passivity.min_real_part(h), passivity.symmetrize_surface(c.kernel + 1j * c.kernel ** 2)])(operators.ConvolutionOperator.from_circulant_kernel(c.kernel).transfer_surface()),
    "memoryless": lambda c: (lambda m: [m.r, m.s, m.conjugate_magnitude, m.is_passive, m.rho_j])(passivity.MemorylessPassivity.from_matrix(c.big[:2, :2])),
    "stability": lambda c: (lambda b: [b.margin, b.is_stable, b.certifies(0.1 * c.big[:c.n, :c.n]), b.spectral_abscissa(0.1 * c.big[:c.n, :c.n])])(passivity.BalancedStability(np.r_[-5.0, c.z2[1:]])),
    # polarization
    "polarization": lambda c: [pol(polarization.polarization(c.z)), pol(polarization.polarization(c.z.real * (1 + 2j))), pol(polarization.polarization_in_plane(c.z, np.eye(c.n)[1], np.eye(c.n)[0]))],
    "isotropy": lambda c: [polarization.is_isotropic(c.z), polarization.is_isotropic(transforms.SequenceTransform(c.n).balanced_set(1)), polarization.sequence_self_product(c.n, 2), polarization.radius_spread(c.z)],
    "spectrum_fixed": lambda c: spectrum(polarization.PolarizedHarmonicSpectrum.analyze(c.x)),
    "spectrum_adaptive": lambda c: spectrum(polarization.PolarizedHarmonicSpectrum.analyze(c.x, polarization.PlaneMode.SIGNAL_ADAPTIVE)),
    # steered convolutions
    "steered": lambda c: (lambda s: [s.apply(c.x), s.linear_part(c.x), s.nonlinear_part(c.x), s.wiener_kernel()])(steered.SteeredConvolution(c.h)),
    "steering": lambda c: [steered.minimal_rotor(c.u), steered.minimal_rotor(-np.eye(c.n)[0]), steered.left_multiplication(np.arange(1.0, 9.0)), steered.cayley_dickson_product(c.big[0, :4], c.big[1, :4]), steered.linear_steering_exists(c.n)],
    "steering_size": lambda c: steered.left_multiplication(c.u),
    # time and frequency
    "stft": lambda c: [f.apply(c.x) for f in (time_frequency.ChannelUniformAnalysis.stft(time_frequency.periodic_hann(4), 2, c.t), time_frequency.ChannelUniformAnalysis.stft(time_frequency.periodic_hann(4), 2, c.t, False), time_frequency.ChannelUniformAnalysis.analytic(c.t))],
    "frame_bounds": lambda c: list(time_frequency.circular_stft_frame_bounds(time_frequency.periodic_hann(4), 2, c.t)),
    "energies": lambda c: time_frequency.piece_energies(c.x, time_frequency.sequence_projectors(c.n)),
    "axes": lambda c: [list(time_frequency.semi_axes(c.z)), np.outer(time_frequency.major_axis(c.z), time_frequency.major_axis(c.z)), time_frequency.instantaneous_symmetrical_components(time_frequency.analytic_signal(c.x)), pol(time_frequency.instantaneous_polarization(time_frequency.analytic_signal(c.x), 2))],
    "turns": lambda c: time_frequency.major_axis_turns(np.array([[np.cos(0.05 * t) * np.exp(1j * t), np.sin(0.05 * t) * np.exp(1j * t)] + [0] * (c.n - 2) for t in range(64)]), np.eye(c.n)[0], np.eye(c.n)[1]),
}

cases = []
for n, t in ((3, 8), (4, 7), (5, 12), (6, 9), (4, 16)):
    normal = lambda *shape: rng.standard_normal(shape)
    c = SimpleNamespace(n=n, t=t, x=normal(t, n), h=normal(t, n), u=normal(n), kernel=normal(n, t), taps=normal(t, n, n), big=normal(18, 18), zr=normal(n), zi=normal(n), cr=normal(n), ci=normal(n), ar=normal(t), ai=normal(t), br=normal(t), bi=normal(t), sr=normal(2, 2), mr=normal(2, 2))
    c.u = c.u / np.linalg.norm(c.u)
    inputs = {k: v for k, v in vars(c).items()}
    c.z, c.z2, c.ka, c.kb = c.zr + 1j * c.zi, c.cr + 1j * c.ci, c.ar + 1j * c.ai, c.br + 1j * c.bi
    c.zs, c.zm = c.sr + 1j * c.mr, c.mr + 0.5j * c.sr
    cases.append((inputs, run(OPERATIONS, c)))
write(sys.argv[1], cases)
