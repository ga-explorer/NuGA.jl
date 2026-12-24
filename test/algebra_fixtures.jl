using NuGA.Algebra


on_euclidean(f) = c -> c.euclidean ? f(c) : throw(ArgumentError("not a Euclidean metric"))

const ALGEBRA_OPERATIONS = Dict{String,Function}(
    (string(f) => (c -> f(c.x, c.y)) for f in (gp, op, lcp, rcp, sp, fdp, hip, cp, acp, egp, elcp, ercp, esp, efdp, ehip, ecp, eacp))...,
    "reverse" => c -> ~c.x, "involution" => c -> grade_involution(c.x), "conjugate" => c -> clifford_conjugate(c.x),
    "sums" => c -> 2.0 * c.x - c.y / 3.0 + 1.5, "norm_squared" => c -> norm_squared(c.x), "enorm" => c -> enorm(c.x),
    "parts" => c -> [grade(c.x, 2), even_part(c.x), odd_part(c.x)], "grades" => c -> grades(c.x, 0.5),
    "inverse" => c -> inv(c.x), "blade_inverse" => c -> inv(c.a), "matrix_inverse" => c -> inverse_by_matrix(c.x),
    "hermitian_inverse" => c -> hermitian_inverse(c.x), "power" => c -> [c.x^3, c.a^-2],
    "dual" => c -> dual(c.x), "undual" => c -> undual(c.x), "edual" => c -> edual(c.x), "eundual" => c -> eundual(c.x),
    "exp" => c -> exp(c.x), "exp_blade" => c -> exp(c.a2), "exp_bivector" => c -> exp(c.b),
    "sin_cos" => c -> [sin(c.b), cos(c.b), sinh(c.b), cosh(c.b)],
    "left_matrix" => c -> left_product_matrix(c.a), "right_matrix" => c -> right_product_matrix(c.a, lcp),
    "is_blade" => c -> [is_blade(c.x), is_blade(c.a), is_blade(c.b)], "is_versor" => c -> [is_versor(c.x), is_versor(c.v)],
    "blade_factors" => c -> blade_factors(c.a),
    # maps
    "outermorphism" => c -> Outermorphism(c.ga, c.m)(c.x), "determinant" => c -> determinant(Outermorphism(c.ga, c.m)),
    "compound" => c -> compound_matrix(Outermorphism(c.ga, c.m), 2),
    "versor" => c -> [Versor(c.v)(c.x), inv(Versor(c.v))(c.x)], "versor_matrix" => c -> to_matrix(Versor(c.v)),
    "versor_of_matrix" => c -> to_matrix(from_matrix(Versor, c.ga, to_matrix(Versor(c.v)))),
    "rotor" => c -> from_bivector(Rotor, 0.5 * c.b)(c.x), "reflector" => c -> Reflector(c.u)(c.x),
    "projector" => c -> Projector(c.a)(c.x), "sequence" => c -> (Versor(c.u) ∘ Outermorphism(c.ga, c.m))(c.x),
    "sequence_versor" => c -> to_versor(MapSequence([Versor(c.u), Versor(c.v)]))(c.x),
    "from_two_vectors" => c -> from_two_vectors(Rotor, c.u, c.w)(c.x),
    "opposite" => on_euclidean(c -> from_two_vectors(Rotor, c.u, -c.u)(c.u)),
    "scaling_rotor" => on_euclidean(c -> from_two_vectors(ScalingRotor, c.u, c.w)(c.u)),
    "givens" => c -> givens(Rotor, c.ga, 1, 3, 0.7)(c.x),
    "angle_and_plane" => on_euclidean(c -> angle_and_plane(from_angle(Rotor, 2.5, c.a2))),
    "frames" => on_euclidean(c -> rotors_to(basis_frame(c.ga), VectorFrame(c.ga, c.q))(c.x)),
    "householder" => on_euclidean(c -> to_matrix.(householder_qr(Outermorphism(c.ga, c.m)))),
    # frames
    "gram" => c -> get_metric_gram_matrix(VectorFrame(c.ga, c.m)),
    "reciprocal" => c -> to_matrix(get_reciprocal_frame(VectorFrame(c.ga, c.m[:, 1:2]))),
    "angles" => c -> euclidean_angles(VectorFrame(c.ga, c.m)),
    "gram_schmidt" => c -> (g = gram_schmidt(VectorFrame(c.ga, c.m)); (curvatures(g), darboux_bivector(g))),
    "subspace" => c -> [f(BladeSubspace(c.a), c.x) for f in (project, reject, reflect, versor_product, complement)],
    # bivectors
    "clustering" => c -> clustering_index(c.b),
    "exp_4d" => c -> exp_bivector_4d(c.b),
    "align_4d" => c -> align_bivectors_4d(c.b, from_bivector(Rotor, c.b2)(c.b) * 2.0)(c.b),
    # The subscripts of NuGApy start at 0.
    "text" => c -> to_ga_latex(grade(c.x, 2), string.(0:7)),
)

function algebra_case(inputs)
    n = isqrt(length(inputs["metric"]))
    matrix(name) = reshape(Float64.(inputs[name]), n, n)
    ga = GeometricAlgebra(matrix("metric"))
    names = (:x, :y, :u, :w, :a, :a2, :b, :b2, :v)
    values = NamedTuple(name => multivector(ga, Float64.(inputs[string(name)])) for name in names)
    return merge(values, (; ga, n, m = matrix("m"), q = matrix("q"), euclidean = inputs["euclidean"] == 1))
end

@testset "Results of NuGApy: algebra" begin
    replay("algebra.toml", ALGEBRA_OPERATIONS, algebra_case; tolerance = 1e-10, tolerances = Dict("reciprocal" => 1e-8, "inverse" => 1e-8, "matrix_inverse" => 1e-8))
end
