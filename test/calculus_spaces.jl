# The calculus of vectors, bivectors, blades and similitudes against NuGApy.
using NuGA.Calculus
using NuGA.Algebra: to_bivector, to_subspace

with_unit_orientation(a) = (c = blade_coordinates(value(a)); c[findfirst(x -> abs(x) > 0.1 * maximum(abs, c), c)] > 0 ? a : -a)

function space_operations(c)
    s = space_of(c["space"])
    v, near = as_vectors(c["v"]), as_vectors(c["near"])
    dv = [as_vectors(d) for d in c["dv"]]
    x = [VectorTangent(s, v[i], dv[i]) for i in 1:8]
    b = [BivectorTangent(bivector(s, as_matrix(m)), as_matrix.(d)) for (m, d) in zip(c["c"], c["dc"])]
    js, jw = (scalar_from_rates(c[k][1], c[k][2:end]) for k in ("s", "w"))
    m = as_matrix(c["a"])
    A, B, T = SubspaceTangent(x[1:2], jw), SubspaceTangent(x[3:4], js), SubspaceTangent(x[5:7], 1.5)
    N = SubspaceTangent([VectorTangent(s, near[i], dv[i+2]) for i in 1:2], jw)
    L = to_subspace(x[8])
    H = SimilitudeTangent(x[1:2], js)
    E = exp(b[1])
    S = with_scaling_factor(E, js)
    results = [
        "x_plus" => () -> x[1] + x[2], "x_minus" => () -> x[1] - v[2], "x_times" => () -> x[1] * js, "x_divide" => () -> x[1] / js,
        "x_inner" => () -> inner_product(x[1], x[2]), "x_norm" => () -> norm(x[1]), "x_dot" => () -> dot(x[1], x[2]),
        "x_wedge" => () -> x[1] ∧ x[2], "x_map" => () -> m * x[1],
        "b_plus" => () -> b[1] + b[2], "b_minus" => () -> b[1] - b[2], "b_times" => () -> b[1] * js, "b_map" => () -> map_using(b[1], m),
        "b_commutator" => () -> commutator(b[1], b[2]), "b_inner" => () -> inner_product(b[1], b[2]), "b_magnitude" => () -> magnitude(b[1]),
        "b_apply" => () -> apply_matrix(b[1], x[1]), "b_left" => () -> left_contraction_with_vector(b[1], x[1]), "b_exp" => () -> E, "b_cayley" => () -> cayley(b[1]),
        "a" => () -> A, "a_times" => () -> A * js, "a_divide" => () -> A / js, "a_weight" => () -> with_weight(A, js), "a_reverse" => () -> ~A,
        "t_involution" => () -> ga_grade_involution(T), "t_conjugate" => () -> ga_clifford_conjugate(T), "a_inverse" => () -> inv(A),
        "a_inner" => () -> inner_product(A, B), "a_magnitude" => () -> magnitude(A), "a_unit" => () -> divide_by_magnitude(A), "a_squared" => () -> squared(A),
        "l_vector" => () -> to_vector(L), "a_bivector" => () -> to_bivector(A), "a_op_l" => () -> A ∧ L, "a_op_x" => () -> A ∧ x[6],
        "a_op_b" => () -> A ∧ B, "a_op_t" => () -> A ∧ T, "l_lc_t" => () -> left_contraction(L, T), "a_lc_t" => () -> left_contraction(A, T),
        "a_lc_b" => () -> left_contraction(A, B), "t_lc_a" => () -> left_contraction(T, A), "t_rc_a" => () -> right_contraction(T, A),
        "t_rc_l" => () -> right_contraction(T, L), "a_fdp_t" => () -> symmetric_inner_product(A, T),
        "x_lc_t" => () -> vector_left_contraction(T, x[1]), "t_rc_x" => () -> vector_right_contraction(T, x[1]),
        "a_undual" => () -> ga_undual(A), "a_dual" => () -> ga_dual(A), "a_hodge" => () -> hodge_dual(A), "a_unhodge" => () -> hodge_undual(A), "a_complement" => () -> complement(A, js),
        "a_map" => () -> map_using(A, m), "project" => () -> project_vector(A, x[5]), "reject" => () -> reject_vector(A, x[5]), "reflect" => () -> reflect_vector(A, x[5]),
        "project_l" => () -> project_subspace(T, A), "reject_l" => () -> reject_subspace(L, A), "reflect_a" => () -> reflect_subspace(B, A),
        "reflect_oi" => () -> opns_reflect_in_ipns_subspace(T, A), "reflect_io" => () -> ipns_reflect_in_opns_subspace(T, A), "reflect_ii" => () -> ipns_reflect_in_ipns_subspace(T, L),
        "mirror" => () -> reflect_in_hyperplane(A, x[6]), "flatten" => () -> project_on_hyperplane(A, x[6]),
        "l_plus" => () -> L + to_subspace(x[4]), "t_minus" => () -> T - SubspaceTangent(x[2:4], jw), "a_plus_own" => () -> A + A * js, "a_plus_b" => () -> A + N,
        "join" => () -> with_unit_orientation(A ∪ L), "meet" => () -> with_unit_orientation(T ∩ SubspaceTangent(x[2:4])), "join_fails" => () -> join(A, value(A)),
        "angles" => () -> get_principal_angles(A, N), "distance" => () -> get_geodesic_distance(A, N), "slerp" => () -> slerp(A, N, scalar_from_rates(0.3, [0.2, -1.0])),
        "mean" => () -> get_karcher_mean([A, N], 200),
        "s" => () -> S, "h" => () -> H, "s_compose" => () -> S * H, "s_inverse" => () -> inv(S), "s_conjugate" => () -> S(H),
        "s_log" => () -> get_logarithm_bivector(S), "s_vector" => () -> S(x[3]), "s_blade" => () -> H(A), "s_bivector" => () -> S(b[2]), "s_factor" => () -> scaling_factor(S),
        "tangent" => () -> tangent_bivector(A, b[2]), "log" => () -> geodesic_logarithm(A, N), "exp" => () -> geodesic_exponential(A, b[2]),
        "transport" => () -> parallel_transport(A, b[1], b[2]), "curvature" => () -> sectional_curvature(A, b[1], b[2]),
        "curvature_plain" => () -> sectional_curvature(value(A), value(b[1]), value(b[2])), "log_plain" => () -> geodesic_logarithm(value(A), value(N)),
        "exp_adjoint" => () -> exponential_adjoint(value(b[1]), m), "log_adjoint" => () -> logarithm_adjoint(value(E), m),
        "exp_condition" => () -> exponential_condition(value(b[1])), "log_condition" => () -> logarithm_condition(value(E)),
    ]
    expects(c, "planes") && push!(results, "planes" => () -> [weight(p) * weight(value(p)) for p in sort(get_invariant_subspaces(b[1]); by = p -> -abs(weight(value(p))))])

    x0, bv, blade, sim = SpaceVector(s, v[1]), value(b[1]), value(A), value(S)
    ra, rs, rb = derivative(A), derivative(S), bivector(s, as_matrix(c["dc"][1][1]))
    fx(x) = x * norm_squared(x) + constant(apply_matrix(value(b[2]), v[2]), x) * dot(x, v[3])
    fb(q) = commutator(q, value(b[2])) * norm_squared(q)
    phi(t) = inner_product(t, value(B)) + magnitude_squared(t)
    psi(t) = dot(t(v[2]), v[3])
    two(t, y) = dot(t(y), v[3])
    g(q) = dot(apply_matrix(q, v[2]), v[3])
    append!(results, [
        "d_x" => () -> differential(fx, x0, dv[1][1]), "d_a" => () -> differential(phi, blade, ra), "d_s" => () -> differential(psi, sim, rs),
        "d_two" => () -> differential(two, (sim, x0), (rs, dv[1][1])),
        "jac_x" => () -> jacobian(fx, x0), "jac_b" => () -> jacobian(fb, bv), "jac_s" => () -> jacobian(t -> t(v[2]), sim),
        "grad_x" => () -> gradient(x -> dot(fx(x), v[4]), x0), "grad_b" => () -> gradient(g, bv), "grad_be" => () -> gradient(g, bv; pairing = :euclidean),
        "grad_a" => () -> gradient(phi, blade), "grad_s" => () -> gradient(psi, sim), "grad_two" => () -> gradient(two, (sim, x0)),
        "div" => () -> divergence(fx, x0), "curl" => () -> curl(fx, x0),
        "second_x" => () -> second_differential(fx, x0, dv[1][1], dv[1][2]).value, "second_b" => () -> second_differential(q -> exp(q)(v[2]), bv, rb).value,
        "second_a" => () -> second_differential(phi, blade, ra).value, "second_s" => () -> second_differential(psi, sim, rs).value,
        "fd_a" => () -> finite_difference(t -> map_using(t, m), blade, ra).value, "fd_s" => () -> finite_difference(t -> t * value(H), sim, rs).value,
        "fd_x" => () -> finite_difference(y -> m * y * dot(y, y), x0, dv[1][1]).value,
    ])
    for (key, f) in results
        check_result(f, c, key, 1e-9)
    end
end

@testset "calculus of spaces" begin
    run_cases(space_operations, "calculus_spaces")
end
