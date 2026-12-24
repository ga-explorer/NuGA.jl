# Replays the operations of fixtures/core.toml, which hold results of NuGApy, and compares the results.

const CORE_OPERATIONS = Dict{String,Function}(
    # vectors
    "inner_product" => c -> inner_product(c.s, c.u, c.v),
    "distance_squared" => c -> distance_squared(c.s, c.u, c.v),
    "metric_weighted" => c -> get_metric_weighted_vector(c.s, c.u),
    "inverse_pseudoscalar_weight" => c -> inverse_pseudoscalar_weight(c.s),
    # blades
    "blade_a" => c -> c.a,
    "add_vectors" => c -> vector(c.s, c.u) - vector(c.s, c.v),
    "hyperplane" => c -> hyperplane_from_normal(c.s, c.u, 1.5),
    "magnitude_squared" => c -> magnitude_squared(c.a),
    "hermitian_norm" => c -> hermitian_norm(c.a),
    "squared" => c -> squared(c.a),
    "metric_volume" => c -> metric_volume(c.a),
    "weighted_gram_determinant" => c -> det(weighted_metric_gram_matrix(c.a)),
    "reverse" => c -> ~c.a,
    "involution" => c -> ga_grade_involution(c.a),
    "clifford_conjugate" => c -> ga_clifford_conjugate(c.a),
    "hermitian_conjugate" => c -> ga_hermitian_conjugate(c.a),
    "inverse" => c -> inv(c.a),
    "hermitian_inverse" => c -> ga_hermitian_inverse(c.a),
    "outer" => c -> c.a ∧ c.b,
    "scalar_product" => c -> c.a ⋅ c.c,
    "left_contraction" => c -> left_contraction(c.a, c.b),
    "right_contraction" => c -> right_contraction(c.a, c.b),
    "vector_left_contraction" => c -> vector_left_contraction(c.a, c.u),
    "vector_right_contraction" => c -> vector_right_contraction(c.a, c.u),
    "hodge_dual" => c -> hodge_dual(c.a),
    "hodge_undual" => c -> hodge_undual(c.a),
    "dual" => c -> ga_dual(c.a),
    "undual" => c -> ga_undual(c.a),
    "complement" => c -> complement(c.a),
    "reciprocal" => c -> get_reciprocal_subspace(c.a),
    "map_using" => c -> map_using(c.a, c.m),
    "zero_out_first" => c -> zero_out_first_rows(c.a, 1),
    "zero_out_last" => c -> zero_out_last_rows(c.a, 1),
    "project_vector" => c -> project_vector(c.a, c.u),
    "projection_matrix" => c -> get_projection_matrix(c.a),
    "project_subspace" => c -> project_subspace(c.a, c.c),
    "reject_subspace" => c -> reject_subspace(vector(c.s, c.u), c.a),
    "reflect_subspace" => c -> reflect_subspace(c.a, c.b),
    "opns_ipns" => c -> opns_reflect_in_ipns_subspace(c.a, c.b),
    "ipns_opns" => c -> ipns_reflect_in_opns_subspace(c.a, c.b),
    "ipns_ipns" => c -> ipns_reflect_in_ipns_subspace(c.a, c.b),
    "reflect_in_hyperplane" => c -> reflect_in_hyperplane(c.a, c.u),
    "project_on_hyperplane" => c -> project_on_hyperplane(c.a, c.u),
    "factor_out_projection" => c -> factor_out_projection_of_vector(c.a, c.u),
    "inverse_projection" => c -> inverse_projection_of_vector(c.a, c.u),
    "decompose" => c -> reduce(vcat, decompose(c.a, c.u, complement(c.a))),
    "principal_angles" => c -> sort(get_principal_angles(c.a, c.c)),
    "gap" => c -> get_gap_distance(c.a, c.c),
    "geodesic" => c -> get_geodesic_distance(c.a, c.c),
    "chordal" => c -> get_chordal_distance(c.a, c.c),
    "blade_distance" => c -> get_blade_distance(c.a, c.c),
    "volume_overlap" => c -> get_volume_overlap(c.a, c.c),
    "slerp" => c -> slerp(c.a, c.c, 0.3),
    "karcher" => c -> get_karcher_mean([c.a, c.c]),
    "least_squares" => c -> solve_constrained_least_squares(c.a, c.m, c.v),
    "total_least_squares" => c -> solve_constrained_total_least_squares(c.a, [c.m; reverse(c.m; dims = 1) .+ 1.0], [c.v; c.u]),
    "reciprocal_basis_frame" => c -> get_reciprocal_frame(c.s, c.m),
    # bivectors
    "bivector_norm" => c -> norm_squared(c.p),
    "bivector_inner" => c -> inner_product(c.p, c.q),
    "quad_blade" => c -> quad_blade_norm_squared(c.p),
    "generator" => c -> get_isometry_generator_matrix(c.p),
    "two_form" => c -> get_2form_matrix(c.p),
    "coefficients_from_generator" => c -> bivector_from_isometry_generator_matrix(c.s, generator_matrix(c.p)),
    "pfaffian" => c -> pfaffian_value(c.p),
    "exp_matrix" => c -> exp_as_matrix(c.p),
    "exp" => c -> exp(c.p),
    "cayley" => c -> get_cayley_transform_rotor(0.2 * c.p),
    "apply_exponential" => c -> apply_exponential(c.p, 2.5, c.u),
    "krylov" => c -> apply_exponential_via_krylov(c.p, c.u, 0.7, 10),
    "commutator" => c -> commutator(c.p, c.q),
    "killing" => c -> killing_form(c.p, c.q),
    "bch" => c -> bch_combinator(c.p, c.q),
    "bivector_slerp" => c -> slerp(0.3 * c.p, 0.3 * c.q, 0.4),
    "bivector_map" => c -> map_using(c.p, c.m),
    "bivector_reflect_vector" => c -> reflect_in_hyperplane(c.p, c.u),
    "bivector_reflect_blade" => c -> reflect_in_subspace(c.p, c.a),
    "solve_support" => c -> solve_support(c.p, apply_matrix(c.p, apply_matrix(c.p, c.u))),
    "blade_exp" => c -> similitude_from_bivector(c.s, bivector_subspace(c.s, c.u, c.v), 1.5),
    # similitudes
    "map_vector" => c -> c.f(c.u),
    "similarity_matrix" => c -> c.f,
    "compose" => c -> c.f * c.g,
    "inverse_map" => c -> inv(c.f),
    "map_subspace" => c -> c.f(c.a),
    "map_bivector" => c -> c.f(c.p),
    "map_similitude" => c -> c.f(c.g),
    "similitude_reflect" => c -> reflect_in_hyperplane(c.f, c.u),
    "in_identity_component" => c -> is_in_identity_component(c.f),
    "has_logarithm" => c -> has_bivector_logarithm(c.f),
    "log_of_exp" => c -> log(exp(0.4 * c.p)),
    "reflection_count" => c -> length(similitude_from_similarity_matrix(c.s, Matrix(c.f))),
    "similarity_scale" => c -> estimate_similarity_scale(c.s, Matrix(c.f)),
    "frame_isometry" => c -> get_optimal_frame_isometry_matrix(c.s, c.m[:, 1:2], c.g(c.m[:, 1:2]) + 1e-3 * c.m[:, 2:3]) * c.m[:, 1:2],
    "frame_rotation" => c -> get_optimal_frame_rotation_matrix(c.s, c.m, c.g(c.m) + 1e-3 * reverse(c.m; dims = 1)),
)

fixture_space(kind, x, n) =
    kind == "grassmann" ? GrassmannSpace(n) :
    kind == "euclidean" ? EuclideanQuadraticSpace(n) :
    kind == "canonical" ? CanonicalQuadraticSpace(x) :
    kind == "witt" ? WittQuadraticSpace(Int(x[1]), Int(x[2])) : SylvesterQuadraticSpace(reshape(x, n, n))

@testset "Results of NuGApy: core" begin
    fixtures = TOML.parsefile(joinpath(@__DIR__, "fixtures", "core.toml"))
    # The metric-polar iterations and the angles of nearly parallel subspaces amplify rounding errors.
    looser = Dict("gap" => 1e-6, "principal_angles" => 1e-7, "geodesic" => 1e-7, "total_least_squares" => 1e-8, "karcher" => 1e-8)
    for i in 1:length(fixtures)
        case = fixtures["case$i"]
        n = case["dimensions"]
        s = fixture_space(case["space"], Float64.(case["parameters"]), n)
        get_matrix(name) = reshape(Float64.(case[name]), n, :)
        c = (; s, u = vec(get_matrix("u")), v = vec(get_matrix("v")), m = get_matrix("m"),
             a = subspace(s, get_matrix("a"), 1.25), b = subspace(s, get_matrix("b"), 1.25), c = subspace(s, get_matrix("c"), 1.25),
             p = bivector(s, get_matrix("p")), q = bivector(s, get_matrix("q")),
             f = similitude(s, get_matrix("f"), 1.5), g = similitude(s, get_matrix("g")))
        @testset "$i $(case["space"]) $name" for (name, expected) in case["results"]
            if expected[1] == "error"
                @test_throws Union{GeometryError,ArgumentError,DimensionMismatch} CORE_OPERATIONS[name](c)
            else
                @test agree(plain(CORE_OPERATIONS[name](c)), Float64.(expected[2:end]), get(looser, name, 1e-9))
            end
        end
    end
end
