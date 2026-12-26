# The calculus of multivectors and surfaces against NuGApy.
using NuGA.Algebra, NuGA.Calculus

function scalar_jets(c)
    x, y = c["x"], c["y"]
    jets = [
        "taylor" => (ScalarJet(taylor_truncation(4), [x, 0.3, -0.2, 0.5, 0.1]), ScalarJet(taylor_truncation(4), [y, -0.4, 0.7, 0.2, -0.3])),
        "directions" => (scalar_from_rates(x, [0.5, -1.0]), scalar_from_rates(y, [2.0, 0.25])),
        "multilinear" => (ScalarJet(multilinear_truncation(3), [x, 1, 0.5, -0.2, 0.3, 0, 0.1, 0.7]),
            ScalarJet(multilinear_truncation(3), [y, 0.2, 1, 0.4, -0.6, 0.3, 0, 0.2])),
    ]
    for (name, (a, b)) in jets
        r = [a + b, a - 2.0, 3.0 - a, a * b, a / b, 2.0 / b, a^3, a^-2, a^0.7, a^b, exp(a), log(a), sqrt(a), sin(a), cos(a), tan(a), sinh(a),
            cosh(a), tanh(a), asin(a), acos(a), atan(a), asinh(a), acosh(b + 1.0), atanh(a), atan(a, b), abs(-a)]
        check(c, name, [q.coefficients for q in r], 1e-13)
    end
end

function operators(c)
    metric = as_matrix(c["metric"])
    n = size(metric, 1)
    ga = GeometricAlgebra(metric)
    X, A, B, C, v, a, b = (multivector(ga, as_floats(c[k])) for k in ("X", "A", "B", "C", "v", "a", "b"))
    f(x) = x * C * ~x + exp(x) * 0.5
    h(x) = x * x * C + lcp(x ∧ C, x) * 2.0
    q(x) = scalar_part(x * x) + x[1] * x[1, 2]
    k(x) = sp(x, x) * x + (x ∧ C)
    t = 1e-11
    check(c, "diff_f", differential(f, X, A), t)
    check(c, "diff_h", differential(h, X, A), t)
    check(c, "diff_q", differential(q, X, A), t)
    check(c, "higher", higher_differential(f, X, A, 3), t)
    check(c, "mixed", mixed_differential(h, X, [A, B, C]), t)
    check(c, "second", second_differential(f, X, A, B), t)
    check(c, "inverse", differential(inv, X, A), 1e-9)
    check(c, "sin", differential(sin, X, A), t)
    check(c, "cosh", second_differential(cosh, X, A, B), t)
    check(c, "power", differential(x -> x^4, X, A), t)
    check(c, "enorm", differential(enorm, X, A), t)
    check(c, "dual", differential(x -> edual(x) * x, X, A), t)
    check(c, "jacobian", jacobian(h, X; grades = [1, 2]).matrix, t)
    check(c, "jacobian_part", jacobian(k, v; grades = 1, output_grades = 2).matrix, t)
    check(c, "outermorphism", differential(x -> outermorphism_of([v + grade(x, 1); a; fill(b, n - 2)], C), A, B), t)
    check(c, "derivative_e", derivative(h, X; pairing = :euclidean), t)
    check(c, "simplicial_e", simplicial_derivative((p, r) -> (p ∧ r) * C, [a, b]; pairing = :euclidean), t)
    for product in (gp, op, lcp, rcp, fdp, hip, cp, acp, egp, elcp, ercp, efdp, ehip, ecp, eacp)
        check(c, "p_$(nameof(product))", differential(x -> product(x, ~x * C), X, A), t)
    end
    if !expects(c, "derivative")
        @test_throws ArgumentError derivative(h, X)
        return
    end
    t = 1e-10
    check(c, "derivative", derivative(h, X), t)
    check(c, "derivative_1", derivative(h, X; grades = 1), t)
    check(c, "derivative_right", derivative(h, X; grades = [0, 2], side = :right), t)
    check(c, "within", derivative(h, X; grades = 1, within = a ∧ b), t)
    check(c, "vector_derivative", vector_derivative(k, v), t)
    check(c, "gradient", gradient(q, v), t)
    check(c, "divergence", divergence(k, v), t)
    check(c, "curl", curl(k, v), t)
    check(c, "laplacian", laplacian(k, v), t)
    check(c, "laplacian_q", laplacian(q, v), t)
    check(c, "adjoint", adjoint_derivative(h, X, B), t)
    check(c, "adjoint_q", adjoint_derivative(q, X, B), t)
    check(c, "simplicial", simplicial_derivative((p, r) -> (p ∧ r) * C, [a, b]), t)
    check(c, "versor_map", differential(x -> versor_map(exp(x), C), a ∧ b, v ∧ a), t)
    check(c, "norm", differential(norm, v, a), t)
end

function surface(c)
    at_ = as_floats(c["at"])
    euclid = c.name in ("surface_torus", "surface_ellipsoid")
    ga = GeometricAlgebra(Matrix(Diagonal(euclid ? [1.0, 1, 1] : [1.0, 1, 1, -1])))
    n = euclid ? 3 : 4
    e = [blade_term(ga, [i], 1.0) for i in 1:n]
    s = Dict(
        "surface_torus" => () -> manifold_from_parametrization((s, t) -> (2 + 0.5cos(t)) * (cos(s) * e[1] + sin(s) * e[2]) + 0.5sin(t) * e[3], 2),
        "surface_surface4" =>
            () -> manifold_from_parametrization((s, t) -> cosh(t) * e[1] + s * t * e[2] + sin(s) * e[3] + 0.3 * s * s * e[4], 2),
        "surface_ellipsoid" => () -> manifold_from_equations(x -> x[1]^2 + 2x[2]^2 + 0.5x[3]^2),
        "surface_hyper" => () -> manifold_from_equations(x -> sp(x, x)),
        "surface_pair" => () -> manifold_from_equations(x -> (sp(x, x), x[1] * x[2] + x[3])),
    )[c.name]()
    parametric = c.name in ("surface_torus", "surface_surface4")
    p = parametric ? at(s, at_...) : at(s, vector(ga, at_))
    d = as_matrix(c["directions"])
    a, b = project(p, vector(ga, d[1, :])), project(p, vector(ga, d[2, :]))
    fixed = vector(ga, [1.0, 2.0, 0.5, 0.3][1:n])
    field(x) = x * x[2] + (x ∧ fixed) + x[1]^2
    f(x) = x[1] * x[2] + sin(x[n])
    t = 1e-11
    check(c, "a", a, t)
    check(c, "blade", tangent_blade(p), t)
    check(c, "second_form", second_fundamental_form(p, a, b), t)
    check(c, "shape_bivector", shape_bivector(p, a), t)
    check(c, "mean_vector", mean_curvature_vector(p), t)
    check(c, "curvature_bivector", curvature_bivector(p, a, b), t)
    check(c, "sectional", sectional_curvature(p, a, b), t)
    check(c, "ricci", ricci_curvature(p, a, b), t)
    check(c, "scalar", scalar_curvature(p), t)
    check(c, "directional", directional_derivative(p, field, a), t)
    check(c, "covariant", directional_derivative(p, field, a; covariant = true), t)
    check(c, "vector_derivative", vector_derivative(p, field), t)
    check(c, "gradient", gradient(p, f), t)
    check(c, "divergence", divergence(p, field), t)
    check(c, "curl", curl(p, field), t)
    check(c, "laplacian_scalar", laplacian(p, f), t)
    check(c, "laplacian_vector", laplacian(p, x -> 2x + sp(x, x) * x), t)
    if expects(c, "normal")
        check(c, "normal", normal_vector(p), t)
        check(c, "shape_operator", shape_operator(p, a), t)
        check(c, "mean", mean_curvature(p), t)
    end
    expects(c, "principal") && check(c, "principal", principal_curvatures(p).values, t)
    if expects(c, "gram")
        g(s, t) = sin(s) * t + s * s
        check(c, "gram", gram_matrix(p), t)
        check(c, "reciprocal", reciprocal_vectors(p), t)
        check(c, "c_laplacian", laplacian(p, g; of_coordinates = true), t)
        check(c, "c_gradient", gradient(p, g; of_coordinates = true), t)
    end
end

run_cases("calculus") do c
    c.name == "scalar_jet" ? scalar_jets(c) : c.name == "operators" ? operators(c) : surface(c)
end
