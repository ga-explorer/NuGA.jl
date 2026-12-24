"""Writes geometry.toml.

Usage: PYTHONPATH=<NuGApy>/src python generate_geometry.py geometry.toml
"""
import sys
from itertools import combinations
from types import SimpleNamespace

import numpy as np
from common import run, write
from nuga.geometry import (AffineSubspace, CanonicalCGaGeometricSpace, PGaGeometricSpace, WittCGaGeometricSpace)
from nuga.geometry.cga_components import CGaBladeComponents
from nuga.linalg import DualQuaternion, Quaternion
from nuga.spaces.euclidean import EuclideanQuadraticSpace

rng = np.random.default_rng(5)


def plain(x):
    """Blades as grade and exterior coordinates, similitudes as matrices, components as kind, attitude, centre and squared radius."""
    if isinstance(x, CGaBladeComponents):
        return [x.kind.value, plain(x.get_vga_attitude()), x.center, x.squared_radius]
    if hasattr(x, "basis_matrix"):
        b = x.basis_matrix
        k = b.shape[1]
        return [k] + [x.weight * float(np.linalg.det(b[list(c), :])) for c in combinations(range(b.shape[0]), k)]
    if hasattr(x, "get_similarity_matrix"):
        return x.get_similarity_matrix()
    if isinstance(x, AffineSubspace):
        return [x.origin, plain(x.linear_subspace_base)]
    if isinstance(x, (tuple, list)):
        return [plain(y) for y in x]
    return x


AFFINE = {
    "local": lambda c: c.s.to_local_coordinates(c.p),
    "project": lambda c: c.s.project(c.p),
    "distance": lambda c: [c.s.distance_to(c.p), c.s.distance_to(c.t), c.s.contains(c.s.project(c.p)), c.s.contains(c.p)],
    "intersection": lambda c: (lambda x: "none" if x is None else [x.origin, x.linear_subspace_base.get_projection_matrix()])(c.s.intersection(c.t)),
    "moved": lambda c: [c.s.translate(c.p), c.s.transform(c.R, c.p)],
    "join": lambda c: c.s.join(c.t),
    "clamped": lambda c: c.s.project_clamped(c.p, [-0.1] * c.k, [0.1] * c.k),
    "dual": lambda c: c.s.hodge_dual(),
    "relations": lambda c: [c.s.is_parallel_to(c.t), c.s.is_orthogonal_to(c.t), c.s.is_parallel_to(c.s.translate(c.p)), c.s.is_orthogonal_to(c.s.hodge_dual())],
    "points": lambda c: AffineSubspace.create_from_points(c.e, list(c.points.T), c.k).project(c.p),
}

# The rigid motions, in PGA and in CGA
MOTIONS = {
    "translation": lambda g, c: [g.translation(c.p), g.translation_from_points(c.p, c.q)],
    "rotation_matrix": lambda g, c: g.euclidean_rotation(c.R),
    "rotation_2d": lambda g, c: g.euclidean_rotation_around_point_2d(c.p, c.angle),
    "rotation_3d": lambda g, c: g.euclidean_rotation_around_axis_3d(c.p, c.q, c.angle),
    "quaternion": lambda g, c: [g.euclidean_rotation_from_quaternion_3d(c.quat), g.euclidean_rotation_from_quaternion_3d(Quaternion(*c.quat))],
    "screw": lambda g, c: [g.screw_motion_3d(c.p, c.q, c.angle, 0.7), g.screw_motion_3d(c.p, c.q, 0.0, 0.7), g.screw_motion_3d(c.p, c.q, c.angle, 0.0)],
    "dual_quaternion": lambda g, c: g.motor_from_dual_quaternion_3d(DualQuaternion.motion(c.p[:3], Quaternion(*c.quat))),
    "hyper_plane_reflection": lambda g, c: g.hyper_plane_reflection(c.u, 0.6),
    "point_reflection": lambda g, c: g.point_reflection(c.p),
    "line_reflection": lambda g, c: getattr(g, "line_reflection_3d", getattr(g, "pga_line_reflection_3d", None))(c.p, c.q),
    "glide_reflection": lambda g, c: getattr(g, "glide_reflection", getattr(g, "pga_glide_reflection", None))(c.u, 0.6, c.p - (c.p @ c.u) * c.u),
    "align_planes": lambda g, c: [getattr(g, "motor_to_align_planes", getattr(g, "pga_motor_to_align_planes", None))(a, 0.6, c.u, -0.4) for a in ((c.v, -c.u) if c.n > 1 else ())],
}

PGA = {
    "elements": lambda g, c: [g.e0(2.0), g.hyper_plane(c.p, 0.5, 2.0), g.point(c.p, 1.5), g.line(c.p, c.q, 1.5), g.direction(c.p, 1.5), g.ideal_line(c.p, 1.5),
                              g.flat(c.p, c.attitude, 1.5), g.euclidean_subspace(c.attitude), g.euclidean_subspace(c.attitude, True)],
    "duals": lambda g, c: [g.dual_point(c.p, 1.5), g.dual_hyper_plane(c.p, 0.5), g.dual_line(c.p, c.q), g.dual_direction(c.p), g.dual_flat(c.p, c.attitude)],
    "flat_from_points": lambda g, c: g.flat_from_points(c.e, *c.points.T),
    "plucker": lambda g, c: g.line_from_plucker(c.p, c.q - (c.p @ c.q) / (c.p @ c.p) * c.p, 1.5),
    "reflection": lambda g, c: g.reflection(g.flat(c.p, c.attitude)),
    "motor": lambda g, c: g.motor_from_bivector(g.line(c.p, c.q)),
    "motor_log": lambda g, c: g.bivector_from_motor(g.euclidean_rotation_around_axis_3d(c.p, c.q, 1.1)),
    "screw_log": lambda g, c: g.bivector_from_motor(g.screw_motion_3d(c.p, c.q, 1.1, 0.5)),
    "interpolate": lambda g, c: g.motor_interpolate(g.translation(c.p), g.screw_motion_3d(c.p, c.q, 1.1, 0.5), 0.3),
    "look_at": lambda g, c: g.motor_look_at_3d(c.p, c.q, c.u),
}

CGA = {
    "basic": lambda g, c: [g.eo(2.0), g.ei(2.0), g.euclidean_pseudoscalar(2.0), g.point(c.p, 1.5), g.ipns_hyper_plane(c.p, 0.6, 1.5), g.ipns_hyper_sphere(c.p, 0.6, 1.5),
                           g.opns_round_seed(c.p, 0.6, 1.5), g.euclidean_subspace(c.attitude), g.get_cga_euclidean_part(g.opns_flat(c.p, c.attitude))],
    "from_points": lambda g, c: [getattr(g, f)(c.e, *c.points.T) for f in ("opns_flat_from_points", "ipns_flat_from_points", "opns_real_round", "ipns_real_round", "opns_imaginary_round", "ipns_imaginary_round")],
    "from_normal": lambda g, c: g.ipns_flat_from_normal(0.4, c.attitude, 1.5),
    "transversion": lambda g, c: g.transversion(c.p),
    "scaling": lambda g, c: [g.scaling(2.5), g.scaling(c.p, 0.4), g.dilation(2.5, c.p)],
    "similitude": lambda g, c: [g.euclidean_similitude(c.e.similitude(c.M, s)) for s in (1.0, 2.5, -0.7)],
    "inversions": lambda g, c: [g.origin_reflection(), g.spherical_inversion(c.p, 1.3), g.origin_hyper_plane_reflection(c.u), g.musical_isomorphism()],
    "musical_matrix": lambda g, c: g.musical_isomorphism_matrix(),
    "circle_reflection": lambda g, c: g.circle_reflection(c.p, 9.0, c.e.vector(c.u), 0.3),
    "circular_rotation": lambda g, c: [g.circular_rotation(c.p, 90.0, c.e.vector(c.u), 0.3, c.angle), g.circular_rotation(c.p, 1.3, c.q, c.angle)],
    "scaled_motion": lambda g, c: [g.scaled_rigid_body_motion(2.5, c.p, c.plane, 0.7, c.angle), g.pga_rigid_body_motion(c.p, c.plane, 0.7, c.angle)],
    "loxodromic": lambda g, c: [g.loxodromic_transformation(c.p, c.q, 0.8), g.loxodromic_transformation(c.p, 1.2, 0.8)],
    "plane_angle": lambda g, c: [g.euclidean_rotation_from_plane_angle(c.plane, c.angle), g.euclidean_rotation_from_plane_angle(c.p, c.q, c.angle)],
}
PREDICATES = ["is_direction", "is_flat", "is_tangent", "is_round", "is_round_or_tangent", "is_point_or_hyper_sphere", "is_hyper_plane"] + [
    f"is_{e}_{s}" for e in ("opns", "ipns") for s in ("direction", "flat", "tangent", "round", "round_or_tangent", "hyper_plane", "hyper_sphere", "point_or_hyper_sphere")]


def add_cga_operations():
    """For each encoding and shape: the encoder, all decoders, the conversions and the normalized blade."""
    def add(name, f):
        CGA[name] = f

    for e in ("opns", "ipns"):
        def blade(g, c, shape, e=e):
            args = {"direction": (), "flat": (c.p,), "tangent": (c.p,), "round": (c.p,)}[shape]
            tail = (c.squared_radius,) if shape == "round" else ()
            return getattr(g, f"{e}_{shape}")(*args, c.attitude, *tail, 1.5)

        for shape in ("direction", "flat", "tangent", "round"):
            x = lambda g, c, shape=shape, blade=blade: blade(g, c, shape)
            add(f"{e}_{shape}", x)
            add(f"{e}_{shape}_predicates", lambda g, c, x=x: [getattr(g, p)(x(g, c)) for p in PREDICATES])
            for s in (shape, "blade"):
                add(f"{e}_{shape}_decode_{s}", lambda g, c, x=x, s=s, e=e: getattr(g, f"decode_{e}_{s}")(x(g, c)))
                add(f"{e}_{shape}_parts_{s}", lambda g, c, x=x, s=s, e=e: [getattr(g, f"decode_{e}_{s}_{p}")(x(g, c)) for p in ("vga_attitude", "cga_attitude", "vga_normal", "cga_normal", "weight")])
                add(f"{e}_{shape}_normalize_{s}", lambda g, c, x=x, s=s, e=e: [getattr(g, f"normalize_{e}_{s}")(x(g, c)), getattr(g, f"normalize_{s}")(x(g, c))])
            add(f"{e}_{shape}_center", lambda g, c, x=x, e=e: getattr(g, f"decode_{e}_blade_center")(x(g, c)))
            add(f"{e}_{shape}_squared_radius", lambda g, c, x=x, e=e: getattr(g, f"decode_{e}_blade_squared_radius")(x(g, c)))
            for target in ("direction", "flat", "tangent", "round"):
                if target != shape:
                    args = lambda c, shape=shape, target=target: ((c.q,) if shape == "direction" and target != "direction" else ()) + ((0.8,) if target == "round" else ())
                    add(f"{e}_{shape}_to_{target}", lambda g, c, x=x, e=e, f=f"{e}_{shape}_to_{target}", args=args: getattr(g, f)(x(g, c), *args(c)))
        for shape in ("flat", "tangent", "round"):
            add(f"{e}_{shape}_distance", lambda g, c, e=e, shape=shape, blade=blade: getattr(g, f"{e}_{shape}_distance_to_point")(blade(g, c, shape), c.q))
        for shape in ("flat", "round"):
            add(f"{e}_{shape}_contains", lambda g, c, e=e, shape=shape, blade=blade: [getattr(g, f"{e}_{shape}_contains_point")(blade(g, c, shape), y) for y in (c.q, c.p)])
            add(f"{e}_{shape}_simplex", lambda g, c, e=e, shape=shape, blade=blade: (lambda pts: [np.linalg.norm(a - b) for a in pts for b in pts])(getattr(g, f"decode_{e}_{shape}_simplex_points")(blade(g, c, shape))))
        add(f"{e}_flat_probe", lambda g, c, e=e, blade=blade: getattr(g, f"decode_{e}_blade")(blade(g, c, "flat"), c.q))
        sphere = lambda g, c, e=e: g.ipns_hyper_sphere(c.p, c.squared_radius, 1.5) if e == "ipns" else g.ipns_hyper_sphere(c.p, c.squared_radius, 1.5).ga_undual()
        plane = lambda g, c, e=e: g.ipns_hyper_plane(c.p, 0.6, 1.5) if e == "ipns" else g.ipns_hyper_plane(c.p, 0.6, 1.5).ga_undual()
        for name, x in (("hyper_sphere", sphere), ("hyper_plane", plane)):
            add(f"{e}_{name}", lambda g, c, x=x, e=e, name=name: getattr(g, f"decode_{e}_{name}")(x(g, c)))
            add(f"{e}_{name}_parts", lambda g, c, x=x, e=e, name=name: [getattr(g, f"decode_{e}_{name}_{p}")(x(g, c)) for p in ("vga_attitude", "cga_attitude", "vga_normal", "cga_normal", "weight", "center")])
            add(f"{e}_{name}_predicates", lambda g, c, x=x: [getattr(g, p)(x(g, c)) for p in PREDICATES])
        add(f"{e}_hyper_sphere_radius", lambda g, c, x=sphere, e=e: [getattr(g, f"decode_{e}_hyper_sphere_squared_radius")(x(g, c)), list(getattr(g, f"decode_{e}_hyper_sphere_weight_and_center")(x(g, c)))])
        add(f"{e}_components", lambda g, c, e=e, blade=blade: (lambda k: [k.signed_radius, k.real_radius, k.is_real_round, k.is_imaginary_round, k.get_weight(), k.normalize(), k.get_vga_attitude(True), k.get_vga_normal(True), k.get_cga_normal()])(getattr(g, f"decode_{e}_round")(blade(g, c, "round"))))
        add(f"{e}_endpoints", lambda g, c, e=e, blade=blade: (lambda a, b: [a + b, np.outer(a, b) + np.outer(b, a)])(*getattr(g, f"decode_{e}_round")(blade(g, c, "round")).get_point_pair_endpoints()))
        add(f"{e}_supporting_points", lambda g, c, e=e, blade=blade: (lambda pts: [np.linalg.norm(y - c.p) for y in pts])(getattr(g, f"decode_{e}_round")(blade(g, c, "round")).get_supporting_points(9)))


add_cga_operations()


def wrap(operations, g=None):
    """Adds the model as an argument and converts the results to numbers."""
    return {k: (lambda c, f=f: plain(f(g, c))) if g else (lambda c, f=f: plain(f(c))) for k, f in operations.items()}


cases = []
for repeat in range(14):
    n = 1 + repeat % 5
    k = [0, 1, 2, 3, 1, 2, 1][repeat % 7]
    k = min(k, n)
    c = SimpleNamespace(n=n, k=k, angle=[0.8, -2.1][repeat % 2], squared_radius=[1.7, -0.6][repeat % 3 == 2])
    c.p, c.q, c.u, c.v = (rng.standard_normal(n) for _ in range(4))
    c.u, c.v = c.u / np.linalg.norm(c.u), c.v / np.linalg.norm(c.v)
    c.R, c.M, c.quat = np.linalg.qr(rng.standard_normal((n, n)))[0], rng.standard_normal((n, min(n, 2))), rng.standard_normal(4)
    c.points, c.A, c.B, c.plane_basis = rng.standard_normal((n, k + 1)), rng.standard_normal((n, k)), rng.standard_normal((n, min(k + 1, n))), rng.standard_normal((n, 2))
    inputs = {name: getattr(c, name) for name in ("n", "k", "angle", "squared_radius", "p", "q", "u", "v", "R", "M", "quat", "points", "A", "B", "plane_basis")}
    c.e = EuclideanQuadraticSpace.euclidean(n)
    c.attitude = c.e.subspace(c.A, 1.2, assume_orthonormal=False) if k else c.e.scalar(1.2)
    c.plane = c.e.subspace(c.plane_basis, -1.0, assume_orthonormal=False)
    c.s, c.t = AffineSubspace(c.p, c.attitude), AffineSubspace(c.q, c.e.subspace(c.B, 1.0, assume_orthonormal=False))
    cases.append(({"model": "affine", **inputs}, run(wrap(AFFINE), c)))
    cases.append(({"model": "pga", **inputs}, run(wrap({**MOTIONS, **PGA}, PGaGeometricSpace.create(n)), c)))
    for model, G in (("canonical", CanonicalCGaGeometricSpace), ("witt", WittCGaGeometricSpace)):
        cases.append(({"model": model, **inputs}, run(wrap({**MOTIONS, **CGA}, G.create(n)), c)))
write(sys.argv[1], cases)
