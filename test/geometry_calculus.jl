# Motions, decoders, and the calculus of the geometric spaces against NuGApy.
using NuGA.Algebra: to_subspace
using NuGA.Calculus, NuGA.Geometry

parts(f::VelocityField) = (f.linear', f.angular, f.scale, f.special')
parts(m::EuclideanMotion) = (m.rotation, m.translation, m.scaling_factor)
parts(v::RigidVelocity) = (v.linear, v.angular, v.scale)
line_parts(x) = (x.direction, x.moment, x.weight)

function motions(c, g, x, v, (d, s, t, _))
    G = GeometryCalculus(g, 2)
    n = dimensions(g)
    turn = exp(outer_product(x[4], x[5]))
    fine = x[3] - x[2] * (dot(x[3], x[2]) / dot(x[2], x[2]))
    first = compose(translation(G, x[1]), euclidean_rotation(G, turn))
    a, b = x[2] / norm(x[2]), x[3] / norm(x[3])
    r(f, key, tolerance = 1e-10) = check_result(f, c, key, tolerance)
    r(() -> translation(G, x[1]), "translation")
    r(() -> hyper_plane_reflection(G, x[2], d), "plane_reflection")
    r(() -> point_reflection(G, x[1]), "point_reflection")
    r(() -> euclidean_rotation(G, turn), "rotation")
    r(() -> parts(decode_motion(g, first.value)), "motion")
    r(() -> parts(velocity_field(g, first)), "field")
    r(() -> glide_reflection(G, a, d, fine), "glide")
    r(() -> glide_reflection(G, x[2], d, x[3]), "bad_glide")
    r(() -> motor_to_align_planes(G, a, d, b, s), "align")
    r(() -> (q = get_velocity(g, first, 2); (parts(q)..., velocity_at(q, v[4]), angular_speed(q))), "velocity")
    r(() -> parts(get_velocity(g, first, 1; in_body = true)), "velocity_body")
    n == 2 && r(() -> euclidean_rotation_around_point_2d(G, x[1], t), "turn")
    if n == 3
        r(() -> euclidean_rotation_around_axis_3d(G, x[1], x[2], t), "turn")
        r(() -> screw_motion_3d(G, x[1], x[2], t, d), "screw")
        r(() -> line_reflection_3d(G, x[1], x[2]), "half_turn")
        r(() -> (q = get_velocity(g, first); (angular_velocity(q), pitch(q), axis_point(q))), "screw_axis")
    end
    return first, turn
end

function projective(c, x, v, jets, plane)
    n = c["n"]
    g = PGaGeometricSpace(n)
    G = GeometryCalculus(g, x[1])
    motions(c, g, x, v, jets)
    d, s, _, w = jets
    f = flat(G, x[1], plane, s)
    ideal = direction(g, v[2])
    r(f, key, tolerance = 1e-10) = check_result(f, c, key, tolerance)
    r(() -> point(G, x[1], w), "point")
    r(() -> hyper_plane(G, x[2], d, w), "hyper_plane")
    r(() -> direction(G, x[2], w), "direction")
    r(() -> f, "flat")
    r(() -> line(G, x[1], x[2], w), "line")
    r(() -> flat_from_points(G, x[1:3]), "from_points")
    r(() -> decode_center(G, f, x[4]), "center", 1e-9)
    r(() -> decode_center(G, point(G, x[1], w)), "center_point", 1e-9)
    r(() -> decode_attitude(G, f), "attitude", 1e-9)
    r(() -> decode_point(G, point(G, x[1], w)), "decode_point", 1e-9)
    r(() -> decode_direction(G, direction(G, x[2], w)), "decode_direction")
    r(() -> values(decode_hyper_plane(G, hyper_plane(G, x[2], d, w))), "decode_plane")
    r(() -> [is_ideal(g, ideal), is_ideal(g, f.value), is_ideal(g, point(g, v[1]))], "ideal", 0)
    r(() -> decode_center(g, ideal), "no_center")
    r(() -> reflection(g, f.value), "reflect_flat", 1e-9)
    r(() -> reflection(g, line(g, v[1], v[2])), "reflect_line", 1e-9)
    r(() -> reflection(g, ideal), "reflect_ideal")
    r(() -> decode_attitude(g, f.value), "plain_attitude", 1e-9)
    r(() -> decode_center(g, f.value, v[4]), "plain_center", 1e-9)
    if n == 3
        m = VectorTangent(x[2].space, cross(v[5], v[2]), [cross(derivative(x[5], k), v[2]) + cross(v[5], derivative(x[2], k)) for k in 1:2])
        r(() -> line_from_plucker(G, x[2], m, w), "plucker")
        r(() -> line_parts(decode_line_3d(G, line(G, x[1], x[2], w))), "decode_line", 1e-9)
    end
end

function conformal(c, x, v, jets, plane)
    n = c["n"]
    g = (c["model"] == "witt" ? WittCGaGeometricSpace : CanonicalCGaGeometricSpace)(n)
    G = GeometryCalculus(g, x[1])
    first, turn = motions(c, g, x, v, jets)
    d, s, t, w = jets
    straight = to_subspace(x[2])
    f, circle, pair = opns_flat(G, x[1], plane, s), opns_round(G, x[1], plane, d, w), opns_round(G, x[1], straight, s, w)
    r(f, key, tolerance = 1e-10) = check_result(f, c, key, tolerance)
    r(() -> transversion(G, x[2]), "transversion")
    r(() -> scaling(G, x[1], s), "scaling")
    r(() -> spherical_inversion(G, x[1], s), "inversion", 1e-6) # the normal of a small sphere far away is nearly null
    r(() -> euclidean_similitude(G, with_scaling_factor(turn, s)), "similitude")
    r(() -> euclidean_rotation_from_plane_angle(G, x[2], x[3], t), "vectors_turn")
    r(() -> parts(velocity_field(g, compose(scaling(G, x[1], s), first))), "scale_field", 1e-9)
    r(() -> parts(decode_motion(g, compose(scaling(g, v[1], 1.4), first.value))), "scale_motion", 1e-9)
    r(() -> parts(decode_motion(g, transversion(g, v[2]))), "no_motion")
    r(() -> point(G, x[1], w), "point")
    r(() -> ipns_hyper_plane(G, x[2], d, w), "hyper_plane")
    r(() -> ipns_hyper_sphere(G, x[1], s, w), "sphere")
    r(() -> opns_direction(G, plane, s), "direction")
    r(() -> f, "flat")
    r(() -> circle, "round")
    r(() -> pair, "pair")
    r(() -> opns_flat_from_points(G, x[2:4]), "flat_points", 1e-9)
    r(() -> opns_real_round(G, x[2:4]), "round_points", 1e-9)
    r(() -> opns_real_round(G, x[2:3]), "pair_points", 1e-9)
    r(() -> decode_opns_flat_center(G, f, x[4]), "flat_center", 1e-9)
    r(() -> decode_opns_flat_vga_attitude(G, f), "flat_attitude", 1e-9)
    r(() -> values(decode_opns_round_center_and_squared_radius(G, circle)), "round_center", 1e-9)
    r(() -> decode_opns_round_vga_attitude(G, circle), "round_attitude", 1e-9)
    r(() -> values(decode_ipns_hyper_sphere_center_and_squared_radius(G, ipns_hyper_sphere(G, x[1], s, w))), "decode_sphere", 1e-9)
    r(() -> opns_flat_distance_to_point(G, opns_flat(G, x[1], straight, s), x[4]), "flat_distance", 1e-9)
    r(() -> opns_round_distance_to_point(G, circle, x[4]), "round_distance", 1e-9)
    r(() -> opns_round_distance_to_point(G, pair, x[4]), "pair_distance", 1e-9)
    n == 2 && r(() -> euclidean_rotation_2d(G, t), "turn_origin")
    n == 3 && r(() -> euclidean_rotation_3d(G, x[2], t), "turn_origin")
    # The matrices on the null coordinates
    m = Geometry.null_matrix(g, first.value)
    @test get_isometry_matrix(Geometry.from_null_matrix(g, m)) ≈ get_isometry_matrix(first.value) rtol = 1e-7
end

run_cases("geometry_calculus") do c
    e = EuclideanQuadraticSpace(c["n"])
    v = as_vectors(c["v"])
    rates = as_matrix(c["number_rates"])
    x = [VectorTangent(e, v[i], as_vectors(c["dv"][i])) for i in 1:6]
    jets = [scalar_from_rates(Float64(c["numbers"][i]), rates[i, :]) for i in 1:4]
    plane = SubspaceTangent(x[2:3], jets[4])
    (c["model"] == "pga" ? projective : conformal)(c, x, v, jets, plane)
end
