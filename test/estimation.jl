# Fitted objects and transformations against NuGApy.
using NuGA.Calculus, NuGA.Estimation, NuGA.Geometry

function objects(c)
    e, k = EuclideanQuadraticSpace(c["n"]), c["k"]
    columns(key) = Matrix(as_matrix(c[key])')
    tangents(x) = [VectorTangent(e, x[:, i], as_vectors(c["dx"][i])) for i in axes(x, 2)]
    flat, ring, w = columns("flat"), columns("ring"), as_floats(c["w"])
    r(f, key, tolerance = 1e-9) = check_result(() -> values(f()), c, key, tolerance)
    r(() -> fit_flat(tangents(flat), k; weights = w), "flat")
    r(() -> fit_flat(flat, k), "flat_plain")
    r(() -> principal_subspace(tangents(flat), k), "subspace")
    r(() -> fit_round(tangents(ring), k + 1; weights = w), "round")
    r(() -> fit_round(ring, k + 1), "round_plain")
    r(() -> fit_round(ring[:, 1:k+1], k + 1), "few")
    r(() -> principal_subspace(Matrix(1.0I, c["n"], c["n"]), k), "isotropic")
end
function transformations(c)
    n, model = c["n"], c["model"]
    g = (model == "pga" ? PGaGeometricSpace : model == "witt" ? WittCGaGeometricSpace : CanonicalCGaGeometricSpace)(n)
    x, y, d, f = (Matrix(as_matrix(c[key])') for key in ("x", "y", "d", "f"))
    weights, group = as_floats(c["w"]), Symbol(c["group"])
    fit = TransformationFit(g, group)
    start = similitude_from_isometry_matrix(g.space, as_matrix(c["start"]))
    parts(q) = (q.transformation, q.residuals, q.is_converged)
    r(f, key, tolerance = 1e-7) = check_result(() -> parts(f()), c, key, tolerance)
    function difference_of_points(versor)
        G = GeometryCalculus(g, versor)
        images = [map_subspace(versor, point(g, x[:, i])) for i in 1:4]
        moved = [model == "pga" ? decode_point(G, p) : decode_ipns_hyper_sphere_center_and_squared_radius(G, p).center for p in images]
        return [p - y[:, i] for (i, p) in enumerate(moved)]
    end
    r(() -> fit_points(fit, x, y; weights), "points")
    r(() -> fit_points(fit, x, y; start), "points_start")
    r(() -> fit_points_to_planes(fit, x, y, f; weights), "to_planes")
    r(() -> fit_lines(fit, x, d, y, f; weights, direction_weight = 0.7), "lines")
    r(() -> fit_planes(fit, x, d, y, f; weights, normal_weight = 0.7), "planes")
    r(() -> fit_spheres(fit, x, as_floats(c["radii"]), y, as_floats(c["images"]); weights), "spheres")
    r(() -> fit_function(difference_of_points, fit; start), "by_function")
    r(() -> fit_points(fit, x, y[:, 2:end]), "bad")
end

run_cases(c -> (c["kind"] == "objects" ? objects : transformations)(c), "estimation")
