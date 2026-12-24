"""Writes linalg.toml and signals.toml.

Usage: PYTHONPATH=<NuGApy>/src python generate_linalg.py linalg.toml signals.toml
"""
import sys
from types import SimpleNamespace

import numpy as np
from common import flat, run, write
from nuga.linalg import *
from nuga.linalg import quaternions as Q
from nuga.signals import vector_signals as S
from nuga.spaces.euclidean import EuclideanQuadraticSpace

rng = np.random.default_rng(11)


def q(x):
    return x.to_array()


def dq(x):
    return [q(x.real), q(x.dual)]


def screw(p):
    return [p.axis, p.angle, p.pitch, p.point, p.distance]


def dn(x):
    return [x.real, x.dual]


OPERATIONS = {
    "planar_rotation": lambda c: PlanarRotation.from_spanning_vectors(c.u, c.v, 0.8).apply(c.m).T,
    "spanning": lambda c: PlanarRotation.from_spanning_vectors(c.u, c.v).to_matrix(),
    "opposite": lambda c: PlanarRotation.from_spanning_vectors(c.u, -c.u).apply(c.u),
    "axes": lambda c: PlanarRotation.from_axes(c.n, 0, 2, 0.4).to_matrix(),
    "projection": lambda c: PlanarRotation.from_spanning_vectors(c.u, c.v).project(c.w),
    "reflections": lambda c: PlanarRotation.from_spanning_vectors(c.u, c.v, 0.8).reflections().to_matrix(),
    "interpolated_rotation": lambda c: PlanarRotation.from_spanning_vectors(c.u, c.v).interpolate_to(PlanarRotation.from_spanning_vectors(c.w, c.v, 2.0), 0.3).to_matrix(),
    "scaling": lambda c: DirectionalScaling(c.u, 2.5).then(HyperplaneReflection(c.v)).inverse().to_matrix(),
    "rotations": lambda c: [MapSequence.rotations(c.r).to_matrix(), sorted(abs(p.angle) for p in MapSequence.rotations(c.r))],
    "orthogonal": lambda c: [MapSequence.orthogonal(-c.r).to_matrix(), len(MapSequence.orthogonal(-c.r)), MapSequence.orthogonal(-c.r).swaps_handedness],
    "orthogonal_reflections": lambda c: [MapSequence.reflections(-c.r).to_matrix(), len(MapSequence.reflections(-c.r))],
    "scalings": lambda c: [MapSequence.scalings(c.m).to_matrix(), MapSequence.scalings(c.m + c.m.T).to_matrix()],
    "scalings_error": lambda c: MapSequence.rotations(c.m),
    "frames": lambda c: interpolate_orthonormal_frames(np.eye(c.n), c.r, 0.4),
    "partial_frames": lambda c: interpolate_orthonormal_frames(np.eye(c.n)[:, :2], c.r[:, :2], 1.0),
    "angles": lambda c: [angle_between(c.u, c.v), half_angle(np.cos(c.angle), np.sin(c.angle))],
    # quaternions
    "axis_angle": lambda c: [q(Quaternion.from_axis_angle(c.a, c.angle)), Quaternion.from_axis_angle(c.a, c.angle).to_matrix()],
    "rotation_vector": lambda c: [q(Quaternion.from_rotation_vector(c.a)), Quaternion.from_rotation_vector(c.a * 2).to_rotation_vector()],
    "from_matrix": lambda c: q(Quaternion.from_matrix(c.q1.to_matrix())),
    "yaw_pitch_roll": lambda c: q(Quaternion.from_yaw_pitch_roll(0.3, -0.5, c.angle)),
    "between": lambda c: [q(Quaternion.between(c.a, c.b)), Quaternion.between(c.a, -c.a).rotate(c.a)],
    "quaternion_algebra": lambda c: [q(c.q1 * c.q2), q(c.q1 / c.q2), q(c.q1.inverse()), q(c.q1.conjugate()), q(c.q1 * 2 - c.q2), c.q1.dot(c.q2), c.q1.norm],
    "rotate": lambda c: [c.q1.rotate(c.a), c.q1.then(c.q2).rotate(c.a)],
    "angle_and_axis": lambda c: list(c.q1.angle_and_axis()),
    "slerp": lambda c: [q(c.q1.normalized().slerp(c.q2.normalized(), 0.3)), q(c.q1.lerp(c.q2, 0.3))],
    "multivector": lambda c: c.q1.to_multivector(),
    # dual quaternions
    "motion": lambda c: [dq(c.g), c.g.to_matrix(), dq(DualQuaternion.from_matrix(c.g.to_matrix()))],
    "screw": lambda c: [dq(c.s), screw(c.s.screw_parameters()), screw(DualQuaternion.translation(c.a).screw_parameters())],
    "motion_algebra": lambda c: [dq(c.g * c.s), dq(c.g.inverse()), dq(c.g.conjugate()), dq((c.g + c.s).normalized()), dn((c.g + c.s).norm()), dn(c.g.scalar_product(c.s))],
    "log_exp": lambda c: [dq(c.g.log()), dq(c.g.log().exp()), dq(c.g.power(0.37)), dq(DualQuaternion.screw(c.a, 0.01, 2.0, c.b).log())],
    "interpolation": lambda c: [dq(c.g.sclerp(c.s, 0.3)), dq(c.g.lerp(c.s, 0.3)), dq(blend([c.g, c.s, -c.g], [0.2, 0.5, 0.3]))],
    "transforms": lambda c: [c.g.transform_points(c.a), c.g.transform_vectors(c.a), dq(c.g.transform_line(c.line)), dq(c.g.transform_plane(c.plane)), dq(c.g.transform_point(c.point))],
    "plane_reflections": lambda c: [dq(c.plane.reflect_point(c.point)), dq(c.plane.reflect_plane(DualQuaternion.plane(c.b, 0.3))), dq(c.plane.reflect_line(c.line))],
    "screw_product": lambda c: dq(c.line.screw_product(DualQuaternion.line_through(c.b, 2 * c.a))),
    "incidence": lambda c: [dq(Q.join_points(c.point, c.point2)), dq(Q.join_line_point(c.line, c.point2)), dq(Q.meet_planes(c.plane, DualQuaternion.plane(c.b, 0.3))),
                            dq(Q.meet_line_plane(c.line, c.plane)), dq(Q.perpendicular_line(c.point, c.plane)), dq(Q.perpendicular_plane(c.point, c.line)),
                            dq(Q.closest_point_to_origin(c.line)), dq(Q.closest_point_to_origin(c.plane))],
    "distances": lambda c: [Q.distance_point_point(c.point, c.point2), Q.distance_point_line(c.point, c.line), Q.distance_point_plane(c.point, c.plane),
                            Q.distance_line_line(c.line, DualQuaternion.line_through(c.b, 2 * c.a))],
}

cases = []
for repeat in range(12):
    n = 3 + repeat % 4
    c = SimpleNamespace(n=n, angle=float(rng.uniform(0, 6)))
    c.u, c.v, c.w, c.m = rng.standard_normal(n), rng.standard_normal(n), rng.standard_normal(n), rng.standard_normal((n, n))
    c.r = np.linalg.qr(rng.standard_normal((n, n)))[0]
    if np.linalg.det(c.r) < 0:
        c.r[:, 0] *= -1
    c.a, c.b, c.c, c.d = (rng.standard_normal(3) for _ in range(4))
    c.q = rng.standard_normal((4, 2))
    inputs = {k: getattr(c, k) for k in ("n", "angle", "u", "v", "w", "m", "r", "a", "b", "c", "d", "q")}
    c.m = c.m.T  # vectors are rows in NuGApy
    c.q1, c.q2 = Quaternion(*c.q[:, 0]), Quaternion(*c.q[:, 1])
    c.g = DualQuaternion.motion(c.a, c.q1)
    c.s = DualQuaternion.screw(c.b, 1.3, 0.7, c.c)
    c.point, c.point2 = DualQuaternion.point(c.a, 2.0), DualQuaternion.point(c.b, -0.5)
    c.line, c.plane = DualQuaternion.line_through(c.c, c.d), DualQuaternion.plane(c.a, 0.6)
    cases.append((inputs, run(OPERATIONS, c)))
write(sys.argv[1], cases)


def polar(p):
    return [p.magnitudes, p.cosines, p.sines, p.angles, p.plane_vectors, p.status]


SIGNAL_OPERATIONS = {
    "polar": lambda c: polar(S.polar_decomposition(c.x, c.reference)),
    "rotations": lambda c: S.polar_rotation_matrices(c.x, c.reference),
    "similarities": lambda c: S.polar_similarity_matrices(c.x, c.reference, antipodal=c.p),
    "raise": lambda c: S.polar_rotation_matrices(c.x, c.reference, antipodal="raise"),
    "normals": lambda c: list(S.polar_reflection_normals(c.x, c.reference, antipodal=c.p)),
    "similitudes": lambda c: [f.get_similarity_matrix() for f in S.polar_similitudes(EuclideanQuadraticSpace.euclidean(c.n), c.x, c.reference) if f is not None],
    "scale_rotate": lambda c: [S.scale_rotate_batch(c.x, c.v, c.reference), S.scale_rotate_batch(c.x, c.v[0], c.reference, antipodal=c.p)],
    "reflections": lambda c: S.map_vectors_by_reflections_batch(np.stack([c.v, c.x + 0.1], axis=1), c.x[:, 0], c.v),
    "convolve": lambda c: S.vv_convolve(c.x, c.h, 0.1, c.reference, method="direct").y,
    "convolve_fft": lambda c: S.vv_convolve(c.x, c.h, 0.1, c.reference, method="fft").y,
    "convolve_at": lambda c: S.vv_convolve_at(c.x, c.h, 0.1, [0, 5, len(c.x) - 1], c.reference),
    "matrix_convolve": lambda c: S.matrix_sequence_convolve(S.polar_similarity_matrices(c.x, c.reference), c.h, 0.5),
    "planes": lambda c: S.canonical_planes(c.n),
    "components": lambda c: S.planar_components(c.x),
    "spectra": lambda c: S.planar_spectra(c.x, 0.1, 0.4, [0.0, 1.0, -2.5]),
    "spectra_dft": lambda c: list(S.planar_spectra_dft(c.x, 0.1, 0.4)),
    "inverse_dft": lambda c: S.planar_inverse_dft(S.planar_spectra_dft(c.x, 0.1, 0.4)[1], 0.1, 0.4, n=c.n),
    "sandwich": lambda c: S.sandwich_fourier_transform(c.x, 0.1, 0.4, np.linalg.qr(c.v.T[:, :2])[0].T, [0.0, 1.0, -2.5]),
}
cases = []
for repeat in range(6):
    n, t, l = 2 + repeat, [20, 32, 45][repeat % 3], [7, 16, 30][repeat % 3]
    c = SimpleNamespace(n=n, reference=repeat % n, x=rng.standard_normal((t, n)), h=rng.standard_normal((l, n)), v=rng.standard_normal((t, n)), p=rng.standard_normal(n))
    c.x[3], c.x[4], c.x[5] = 0.0, 0.0, 0.0
    c.x[4, c.reference], c.x[5, c.reference] = 2.0, -3.0
    cases.append(({"n": n, "reference": c.reference + 1, "x": c.x, "h": c.h, "v": c.v, "p": c.p}, run(SIGNAL_OPERATIONS, c)))
write(sys.argv[2], cases)
