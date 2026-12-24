"""Writes core.toml: results of NuGApy for random blades, bivectors and similitudes in many spaces.

Usage: PYTHONPATH=<NuGApy>/src python generate_core.py core.toml

Every result is stored in a form that does not depend on the choice of a frame: blades by their coordinates in the
exterior algebra, bivectors by their coefficient matrix, similitudes by their matrix. Matrices are stored by columns.
"""
import itertools
import sys
import warnings

import numpy as np
from nuga.spaces.canonical import CanonicalQuadraticSpace
from nuga.spaces.euclidean import EuclideanQuadraticSpace
from nuga.spaces.grassmann import GrassmannSpace
from nuga.spaces.sylvester import SylvesterQuadraticSpace
from nuga.spaces.witt import WittQuadraticSpace

warnings.simplefilter("ignore")
rng = np.random.default_rng(20240607)


def flat(x):
    """List of floats of a result, prefixed by its kind."""
    if hasattr(x, "subspace_dimensions"):
        n, k = x.space_dimensions, x.subspace_dimensions
        minors = [x.weight * (np.linalg.det(x.basis_matrix[list(c), :]) if k else 1.0) for c in itertools.combinations(range(n), k)]
        return ["blade", k] + [float(m) for m in minors]
    if hasattr(x, "coefficients_matrix"):
        return ["bivector"] + flat(x.coefficients_matrix)[1:]
    if hasattr(x, "get_similarity_matrix"):
        return ["similitude"] + flat(x.get_similarity_matrix())[1:]
    if isinstance(x, (bool, np.bool_)):
        return ["bool", bool(x)]
    if isinstance(x, tuple):
        return ["tuple"] + [v for y in x for v in flat(y)[1:]]
    a = np.asarray(x, dtype=float)
    return ["numbers"] + [float(v) for v in a.T.ravel()]


def literal(v):
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (int, str)):
        return repr(v).replace("'", '"')
    return repr(float(v))


SPACES = [
    ("grassmann", GrassmannSpace.grassmann(4), [4]),
    ("euclidean", EuclideanQuadraticSpace.euclidean(3), [3]),
    ("euclidean", EuclideanQuadraticSpace.euclidean(6), [6]),
] + [("canonical", CanonicalQuadraticSpace.canonical(e), e) for e in (
    [1, 1, -1], [1, 1, 1, -1], [1, 1, 1, 1, -1], [1, -1, 1, -1], [-1, -1, -1, -1], [1, 1, 1, 0], [1, 1, -1, 0, 0], [1, -1, -1, 1, 1, -1])
] + [("witt", WittQuadraticSpace.witt(p, q), [p, q]) for p, q in ((3, 1), (2, 2), (1, 4), (3, 0))]
for diagonal in ([1.0, 2.0, 3.0], [2.0, -0.5, 1.5, 3.0], [1.0, -1.0, 2.0, 0.0], [-2.0, -1.0, 0.5, -0.7, 1.0]):
    n = len(diagonal)
    q = np.linalg.qr(rng.standard_normal((n, n)))[0]
    m = q @ np.diag(diagonal) @ q.T
    m = 0.5 * (m + m.T)
    SPACES.append(("sylvester", SylvesterQuadraticSpace.sylvester(m), m.T.ravel()))

OPERATIONS = {
    # vectors
    "inner_product": lambda c: c.s.inner_product(c.u, c.v),
    "distance_squared": lambda c: c.s.distance_squared(c.u, c.v),
    "metric_weighted": lambda c: c.s.get_metric_weighted_vector(c.u),
    "inverse_pseudoscalar_weight": lambda c: c.s.inverse_pseudoscalar_weight(),
    # blades
    "blade_a": lambda c: c.a,
    "add_vectors": lambda c: c.s.vector(c.u) - c.s.vector(c.v),
    "hyperplane": lambda c: c.s.hyperplane_from_normal(c.u, 1.5),
    "magnitude_squared": lambda c: c.a.magnitude_squared(),
    "hermitian_norm": lambda c: c.a.hermitian_norm(),
    "squared": lambda c: c.a.squared(),
    "metric_volume": lambda c: c.a.metric_volume(),
    "weighted_gram_determinant": lambda c: np.linalg.det(c.a.weighted_metric_gram_matrix),
    "reverse": lambda c: c.a.ga_reverse(),
    "involution": lambda c: c.a.ga_grade_involution(),
    "clifford_conjugate": lambda c: c.a.ga_clifford_conjugate(),
    "hermitian_conjugate": lambda c: c.a.ga_hermitian_conjugate(),
    "inverse": lambda c: c.a.ga_inverse(),
    "hermitian_inverse": lambda c: c.a.ga_hermitian_inverse(),
    "outer": lambda c: c.a.ga_op(c.b),
    "scalar_product": lambda c: c.a.inner_product(c.c),
    "left_contraction": lambda c: c.a.left_contraction(c.b),
    "right_contraction": lambda c: c.a.right_contraction(c.b),
    "vector_left_contraction": lambda c: c.a.vector_left_contraction(c.u),
    "vector_right_contraction": lambda c: c.a.vector_right_contraction(c.u),
    "hodge_dual": lambda c: c.a.hodge_dual(),
    "hodge_undual": lambda c: c.a.hodge_undual(),
    "dual": lambda c: c.a.ga_dual(),
    "undual": lambda c: c.a.ga_undual(),
    "complement": lambda c: c.a.complement(),
    "reciprocal": lambda c: c.a.get_reciprocal_subspace(),
    "map_using": lambda c: c.a.map_using(c.m),
    "zero_out_first": lambda c: c.a.zero_out_first_rows(1),
    "zero_out_last": lambda c: c.a.zero_out_last_rows(1),
    "project_vector": lambda c: c.a.project_vector(c.u),
    "projection_matrix": lambda c: c.a.get_projection_matrix(),
    "project_subspace": lambda c: c.a.project_subspace(c.c),
    "reject_subspace": lambda c: c.s.vector(c.u).reject_subspace(c.a),
    "reflect_subspace": lambda c: c.a.reflect_subspace(c.b),
    "opns_ipns": lambda c: c.a.opns_reflect_in_ipns_subspace(c.b),
    "ipns_opns": lambda c: c.a.ipns_reflect_in_opns_subspace(c.b),
    "ipns_ipns": lambda c: c.a.ipns_reflect_in_ipns_subspace(c.b),
    "reflect_in_hyperplane": lambda c: c.a.reflect_in_hyper_plane(c.u),
    "project_on_hyperplane": lambda c: c.a.project_on_hyper_plane(c.u),
    "factor_out_projection": lambda c: c.a.factor_out_projection_of_vector(c.u),
    "inverse_projection": lambda c: c.a.inverse_projection_of_vector(c.u),
    "decompose": lambda c: c.a.decompose(c.u, c.a.complement()),
    "principal_angles": lambda c: sorted(c.a.get_principal_angles(c.c)),
    "gap": lambda c: c.a.get_gap_distance(c.c),
    "geodesic": lambda c: c.a.get_geodesic_distance(c.c),
    "chordal": lambda c: c.a.get_chordal_distance(c.c),
    "blade_distance": lambda c: c.a.get_blade_distance(c.c),
    "volume_overlap": lambda c: c.a.get_volume_overlap(c.c),
    "slerp": lambda c: c.a.slerp(c.c, 0.3),
    "karcher": lambda c: c.a.get_karcher_mean([c.a, c.c]),
    "least_squares": lambda c: c.a.solve_constrained_least_squares(c.m, c.v),
    "total_least_squares": lambda c: c.a.solve_constrained_total_least_squares(np.vstack([c.m, c.m[::-1] + 1.0]), np.concatenate([c.v, c.u])),
    "reciprocal_basis_frame": lambda c: c.s.get_reciprocal_frame(c.m),
    # bivectors
    "bivector_norm": lambda c: c.p.norm_squared(),
    "bivector_inner": lambda c: c.p.inner_product(c.q),
    "quad_blade": lambda c: c.p.quad_blade_norm_squared(),
    "generator": lambda c: c.p.get_isometry_generator_matrix(),
    "two_form": lambda c: c.p.get_2form_matrix(),
    "coefficients_from_generator": lambda c: c.s.bivector(c.p.coefficients_matrix) if c.s.is_euclidean else c.s.bivector_from_isometry_generator_matrix(c.p.generator_matrix),
    "pfaffian": lambda c: c.p.pfaffian_value(),
    "exp_matrix": lambda c: c.p.exp_as_matrix(),
    "exp": lambda c: c.p.exp(),
    "cayley": lambda c: (c.p * 0.2).get_cayley_transform_rotor(),
    "apply_exponential": lambda c: c.p.apply_exponential(2.5, c.u),
    "krylov": lambda c: c.p.apply_exponential_via_krylov(c.u, 0.7, 10),
    "commutator": lambda c: c.p.commutator(c.q),
    "killing": lambda c: c.p.killing_form(c.q),
    "bch": lambda c: c.p.bch_combinator(c.q),
    "bivector_slerp": lambda c: (c.p * 0.3).slerp(c.q * 0.3, 0.4),
    "bivector_map": lambda c: c.p.map_using(c.m),
    "bivector_reflect_vector": lambda c: c.p.reflect_in_hyperplane(c.u),
    "bivector_reflect_blade": lambda c: c.p.reflect_in_subspace(c.a),
    "solve_support": lambda c: c.p.solve_support(c.p.apply_matrix(c.p.apply_matrix(c.u))),
    "blade_exp": lambda c: c.s.similitude_from_bivector(c.s.bivector_subspace(c.u, c.v), 1.5),
    # similitudes
    "map_vector": lambda c: c.f.map_vector(c.u),
    "similarity_matrix": lambda c: c.f,
    "compose": lambda c: c.f * c.g,
    "inverse_map": lambda c: c.f.get_inverse(),
    "map_subspace": lambda c: c.f.map_subspace(c.a),
    "map_bivector": lambda c: c.f.map_bivector(c.p),
    "map_similitude": lambda c: c.f.map_similitude(c.g),
    "similitude_reflect": lambda c: c.f.reflect_in_hyperplane(c.u),
    "in_identity_component": lambda c: c.f.is_in_identity_component(),
    "has_logarithm": lambda c: c.f.has_bivector_logarithm(),
    "log_of_exp": lambda c: (c.p * 0.4).exp().get_logarithm_bivector(),
    "reflection_count": lambda c: c.s.similitude_from_similarity_matrix(c.f.get_similarity_matrix()).count,
    "similarity_scale": lambda c: c.s.estimate_similarity_scale(c.f.get_similarity_matrix()),
    "frame_isometry": lambda c: c.s.get_optimal_frame_isometry_matrix(c.m[:, :2], c.g.map_column_vectors(c.m[:, :2]) + 1e-3 * c.m[:, 1:3]) @ c.m[:, :2],
    "frame_rotation": lambda c: c.s.get_optimal_frame_rotation_matrix(c.m, c.g.map_column_vectors(c.m) + 1e-3 * c.m[::-1]),
}


class Case:
    pass


out = open(sys.argv[1], "w")
print("# Written by generate_core.py from the results of NuGApy 0.6.2. Do not edit.", file=out)
number = 0
for kind, space, parameters in SPACES:
    n = space.dimensions
    for repeat in range(4):
        number += 1
        c = Case()
        c.s = space
        c.u, c.v = rng.standard_normal(n), rng.standard_normal(n)
        ka, kb = int(rng.integers(1, n)), int(rng.integers(1, n))
        frames = {"a": rng.standard_normal((n, ka)), "b": rng.standard_normal((n, kb)), "c": rng.standard_normal((n, ka))}
        for name, frame in frames.items():
            setattr(c, name, space.subspace(frame, 1.25))
        skew = []
        for name in "pq":
            x = rng.uniform(-0.6, 0.6, (n, n))
            skew.append(x - x.T)
            setattr(c, name, space.bivector(x - x.T) if kind == "grassmann" else space.bivector_from_coefficients_matrix(x - x.T))
        c.m = rng.standard_normal((n, n))
        normals = []
        for name, count, scale in (("f", 1 + repeat % 4, 1.5), ("g", 2, 1.0)):
            while True:
                x = rng.standard_normal((n, count))
                if all(abs(space.norm_squared(y)) > 0.3 for y in x.T):
                    break
            normals.append(x)
            setattr(c, name, space.similitude(x, scale))
        data = {"u": c.u, "v": c.v, **frames, "p": skew[0], "q": skew[1], "m": c.m, "f": normals[0], "g": normals[1]}
        print(f'\n[case{number}]\nspace = "{kind}"\nparameters = [{", ".join(literal(float(x)) for x in parameters)}]\ndimensions = {n}', file=out)
        for name, x in data.items():
            print(f"{name} = [{', '.join(literal(v) for v in np.asarray(x).T.ravel())}]", file=out)
        print(f"[case{number}.results]", file=out)
        for name, operation in OPERATIONS.items():
            try:
                result = flat(operation(c))
            except (ValueError, RuntimeError, ArithmeticError, NotImplementedError) as error:
                result = ["error"]
            print(f"{name} = [{', '.join(literal(v) for v in result)}]", file=out)
