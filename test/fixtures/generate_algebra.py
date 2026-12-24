"""Writes algebra.toml: products, inverses, functions and maps of multivectors in algebras of several metrics.

Usage: PYTHONPATH=<NuGApy>/src python generate_algebra.py algebra.toml
"""
import sys
from types import SimpleNamespace

import numpy as np
from common import run, write
from nuga.algebra import *
from nuga.spaces.basis_specs import QuadraticSpaceBasisSpecs
from nuga.spaces.canonical import CanonicalQuadraticSpace

rng = np.random.default_rng(7)
EUCLIDEAN = {(3, 0, 0), (4, 0, 0), (5, 0, 0)}


def euclidean(f):
    def g(c):
        if not c.euclidean:
            raise ValueError
        return f(c)
    return g


def regular(c):
    if c.ga.form.is_degenerate:
        raise ValueError
    return c.x


OPERATIONS = {name: (lambda c, name=name: getattr(c.x, name)(c.y)) for name in
              "gp op lcp rcp sp fdp hip cp acp egp elcp ercp esp efdp ehip ecp eacp".split()}
OPERATIONS |= {
    "reverse": lambda c: ~c.x, "involution": lambda c: c.x.grade_involution(), "conjugate": lambda c: c.x.clifford_conjugate(),
    "sums": lambda c: 2.0 * c.x - c.y / 3.0 + 1.5, "norm_squared": lambda c: c.x.norm_squared(), "enorm": lambda c: c.x.enorm(),
    "parts": lambda c: [c.x.grade(2), c.x.even_part(), c.x.odd_part()], "grades": lambda c: c.x.grades(0.5),
    "inverse": lambda c: c.x.inverse(), "blade_inverse": lambda c: c.a.inverse(), "matrix_inverse": lambda c: c.x.inverse_by_matrix(),
    "hermitian_inverse": lambda c: c.x.hermitian_inverse(), "power": lambda c: [c.x ** 3, c.a ** -2],
    "dual": lambda c: regular(c).dual(), "undual": lambda c: c.x.undual(), "edual": lambda c: c.x.edual(), "eundual": lambda c: c.x.eundual(),
    "exp": lambda c: c.x.exp(), "exp_blade": lambda c: c.a2.exp(), "exp_bivector": lambda c: c.b.exp(),
    "sin_cos": lambda c: [c.b.sin(), c.b.cos(), c.b.sinh(), c.b.cosh()],
    "left_matrix": lambda c: c.a.left_product_matrix("gp"), "right_matrix": lambda c: c.a.right_product_matrix("lcp"),
    "is_blade": lambda c: [c.x.is_blade(), c.a.is_blade(), c.b.is_blade()], "is_versor": lambda c: [c.x.is_versor(), c.v.is_versor()],
    "blade_factors": lambda c: (lambda f: [f[0], f[1]])(blade_factors(c.a)),
    # maps
    "outermorphism": lambda c: Outermorphism(c.ga, c.m)(c.x), "determinant": lambda c: Outermorphism(c.ga, c.m).determinant(),
    "compound": lambda c: Outermorphism(c.ga, c.m).compound_matrix(2),
    "versor": lambda c: [Versor(c.v)(c.x), Versor(c.v).inverse()(c.x)], "versor_matrix": lambda c: Versor(c.v).to_matrix(),
    "versor_of_matrix": lambda c: Versor.from_matrix(c.ga, Versor(c.v).to_matrix()).to_matrix(),
    "rotor": lambda c: Rotor.from_bivector(c.b * 0.5)(c.x), "reflector": lambda c: Reflector(c.u)(c.x),
    "projector": lambda c: Projector(c.a)(c.x), "sequence": lambda c: (Versor(c.u) @ Outermorphism(c.ga, c.m))(c.x),
    "sequence_versor": lambda c: MapSequence([Versor(c.u), Versor(c.v)]).to_versor()(c.x),
    "from_two_vectors": lambda c: Rotor.from_two_vectors(c.u, c.w)(c.x), "opposite": euclidean(lambda c: Rotor.from_two_vectors(c.u, -c.u)(c.u)),
    "scaling_rotor": euclidean(lambda c: ScalingRotor.from_vectors_pair(c.u, c.w)(c.u)),
    "givens": lambda c: Rotor.givens(c.ga, 0, 2, 0.7)(c.x),
    "angle_and_plane": euclidean(lambda c: list(Rotor.from_angle(2.5, c.a2).angle_and_plane())),
    "frames": euclidean(lambda c: VectorFrame.from_matrix(c.ga, np.eye(c.n)).rotors_to(VectorFrame.from_matrix(c.ga, c.q))(c.x)),
    "householder": euclidean(lambda c: [householder_qr(Outermorphism(c.ga, c.m))[i].to_matrix() for i in (0, 1)]),
    # frames
    "gram": lambda c: VectorFrame.from_matrix(c.ga, c.m).gram_matrix(), "reciprocal": lambda c: VectorFrame.from_matrix(c.ga, c.m[:, :2]).reciprocal().to_matrix(),
    "angles": lambda c: VectorFrame.from_matrix(c.ga, c.m).euclidean_angles(),
    "gram_schmidt": lambda c: [VectorFrame.from_matrix(c.ga, c.m).gram_schmidt().curvatures(), VectorFrame.from_matrix(c.ga, c.m).gram_schmidt().darboux_bivector()],
    "subspace": lambda c: [f(c.x) for s in [BladeSubspace(c.a)] for f in (s.project, s.reject, s.reflect, s.versor_product, s.complement)],
    # bivectors
    "clustering": lambda c: clustering_index(c.b),
    "exp_4d": lambda c: exp_bivector_4d(c.b),
    "align_4d": lambda c: align_bivectors_4d(c.b, Rotor.from_bivector(c.b2)(c.b) * 2.0)(c.b),
    "text": lambda c: c.x.grade(2).to_latex(),
}

cases = []
metrics = [(3, 0, 0), (4, 0, 0), (5, 0, 0), (3, 1, 0), (2, 2, 0), (3, 0, 1), (1, 2, 1), "diagonal", "general", "degenerate"]
for metric in metrics:
    for repeat in range(3):
        if metric == "diagonal":
            m = np.diag([2.0, -0.5, 1.0, 3.0])
        elif metric in ("general", "degenerate"):
            q = np.linalg.qr(rng.standard_normal((4, 4)))[0]
            m = q @ np.diag([1.0, -2.0, 0.7, 1.5 if metric == "general" else 0.0]) @ q.T
            m = 0.5 * (m + m.T)
        else:
            m = np.diag([1.0] * metric[0] + [-1.0] * metric[1] + [0.0] * metric[2])
        ga = GeometricAlgebra.from_metric(m)
        n = len(m)
        c = SimpleNamespace(ga=ga, n=n, euclidean=metric in EUCLIDEAN)
        c.x, c.y = ga.random_multivector(rng), ga.random_multivector(rng)
        c.u, c.w = ga.random_vector(rng), ga.random_vector(rng)
        c.a, c.a2 = ga.random_blade(rng, 1 + repeat), ga.random_blade(rng, 2)
        c.b, c.b2 = ga.random_k_vector(rng, 2), ga.random_k_vector(rng, 2)
        c.v = ga.geometric_product([ga.random_vector(rng) for _ in range(1 + repeat)])
        c.m, c.q = rng.standard_normal((n, n)), np.linalg.qr(rng.standard_normal((n, n)))[0]
        if np.linalg.det(c.q) < 0:
            c.q[:, 0] *= -1
        inputs = {k: getattr(c, k).to_array() for k in ("x", "y", "u", "w", "a", "a2", "b", "b2", "v")}
        inputs |= {"metric": m, "m": c.m, "q": c.q, "euclidean": int(c.euclidean)}
        cases.append((inputs, run(OPERATIONS, c)))
write(sys.argv[1], cases)
