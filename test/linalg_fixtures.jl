using NuGA.Algebra
using NuGA.LinAlg

plain(q::Quaternion) = Vector(q)
plain(q::DualQuaternion) = [plain(q.real); plain(q.dual)]
plain(x::NuGA.LinAlg.DualNumber) = [x.real, x.dual]
plain(p::NuGA.LinAlg.ScrewParameters) = [p.axis; p.angle; p.pitch; p.point; p.distance]

const LINALG_OPERATIONS = Dict{String,Function}(
    "planar_rotation" => c -> from_spanning_vectors(PlanarRotation, c.u, c.v, 0.8)(c.m),
    "spanning" => c -> to_matrix(from_spanning_vectors(PlanarRotation, c.u, c.v)),
    "opposite" => c -> from_spanning_vectors(PlanarRotation, c.u, -c.u)(c.u),
    "axes" => c -> to_matrix(from_axes(PlanarRotation, c.n, 1, 3, 0.4)),
    "projection" => c -> project(from_spanning_vectors(PlanarRotation, c.u, c.v), c.w),
    "reflections" => c -> to_matrix(reflections(from_spanning_vectors(PlanarRotation, c.u, c.v, 0.8))),
    "interpolated_rotation" => c -> to_matrix(interpolate_to(from_spanning_vectors(PlanarRotation, c.u, c.v),
                                                             from_spanning_vectors(PlanarRotation, c.w, c.v, 2.0), 0.3)),
    "scaling" => c -> to_matrix(inv(then(DirectionalScaling(c.u, 2.5), HyperplaneReflection(c.v)))),
    "rotations" => c -> (s = rotations_of(c.r); (to_matrix(s), sort([abs(p.angle) for p in s]))),
    "orthogonal" => c -> (s = orthogonal_factors(-c.r); (to_matrix(s), length(s), swaps_handedness(s))),
    "orthogonal_reflections" => c -> (s = reflections_of(-c.r); (to_matrix(s), length(s))),
    "scalings" => c -> (to_matrix(scalings_of(c.m')), to_matrix(scalings_of(c.m + c.m'))),
    "scalings_error" => c -> rotations_of(c.m),
    "frames" => c -> interpolate_orthonormal_frames(NuGA.eye(c.n), c.r, 0.4),
    "partial_frames" => c -> interpolate_orthonormal_frames(NuGA.eye(c.n)[:, 1:2], c.r[:, 1:2], 1.0),
    "angles" => c -> (angle_between(c.u, c.v), half_angle(cos(c.angle), sin(c.angle))),
    # quaternions
    "axis_angle" => c -> (q = from_axis_angle(Quaternion, c.a, c.angle); (plain(q), to_matrix(q))),
    "rotation_vector" => c -> (plain(from_rotation_vector(Quaternion, c.a)), to_rotation_vector(from_rotation_vector(Quaternion, 2c.a))),
    "from_matrix" => c -> plain(from_matrix(Quaternion, to_matrix(c.q1))),
    "yaw_pitch_roll" => c -> plain(from_yaw_pitch_roll(Quaternion, 0.3, -0.5, c.angle)),
    "between" => c -> (plain(from_two_vectors(Quaternion, c.a, c.b)), from_two_vectors(Quaternion, c.a, -c.a)(c.a)),
    "quaternion_algebra" => c -> plain.((c.q1 * c.q2, c.q1 / c.q2, inv(c.q1), conj(c.q1), 2c.q1 - c.q2, dot(c.q1, c.q2), norm(c.q1))),
    "rotate" => c -> (c.q1(c.a), then(c.q1, c.q2)(c.a)),
    "angle_and_axis" => c -> angle_and_axis(c.q1),
    "slerp" => c -> plain.((slerp(normalize(c.q1), normalize(c.q2), 0.3), lerp(c.q1, c.q2, 0.3))),
    "multivector" => c -> to_multivector(c.q1),
    # dual quaternions
    "motion" => c -> plain.((c.g, to_matrix(c.g), from_matrix(DualQuaternion, to_matrix(c.g)))),
    "screw" => c -> plain.((c.s, screw_parameters(c.s), screw_parameters(translation(c.a)))),
    "motion_algebra" => c -> plain.((c.g * c.s, inv(c.g), conj(c.g), normalize(c.g + c.s), norm(c.g + c.s), scalar_product(c.g, c.s))),
    "log_exp" => c -> plain.((log(c.g), exp(log(c.g)), c.g^0.37, log(screw(c.a, 0.01, 2.0, c.b)))),
    "interpolation" => c -> plain.((sclerp(c.g, c.s, 0.3), lerp(c.g, c.s, 0.3), blend([c.g, c.s, -c.g], [0.2, 0.5, 0.3]))),
    "transforms" => c -> plain.((transform_points(c.g, c.a), transform_vectors(c.g, c.a), transform_line(c.g, c.line),
                                 transform_plane(c.g, c.plane), transform_point(c.g, c.point))),
    "plane_reflections" => c -> plain.((reflect_point(c.plane, c.point), reflect_plane(c.plane, dual_plane(c.b, 0.3)), reflect_line(c.plane, c.line))),
    "screw_product" => c -> plain(screw_product(c.line, line_through(c.b, 2c.a))),
    "incidence" => c -> plain.((join_points(c.point, c.point2), join_line_point(c.line, c.point2), meet_planes(c.plane, dual_plane(c.b, 0.3)),
                                meet_line_plane(c.line, c.plane), perpendicular_line(c.point, c.plane), perpendicular_plane(c.point, c.line),
                                closest_point_to_origin(c.line), closest_point_to_origin(c.plane))),
    "distances" => c -> (distance_point_point(c.point, c.point2), distance_point_line(c.point, c.line), distance_point_plane(c.point, c.plane),
                         distance_line_line(c.line, line_through(c.b, 2c.a))),
)

function linalg_case(inputs)
    n = inputs["n"]
    x(name) = Float64.(inputs[name])
    q = reshape(x("q"), 4, 2)
    q1, q2 = Quaternion(q[:, 1]...), Quaternion(q[:, 2]...)
    a, b, c, d = x("a"), x("b"), x("c"), x("d")
    return (; n, angle = inputs["angle"], u = x("u"), v = x("v"), w = x("w"), m = reshape(x("m"), n, n), r = reshape(x("r"), n, n),
            a, b, q1, q2, g = motion(a, q1), s = screw(b, 1.3, 0.7, c), point = dual_point(a, 2.0), point2 = dual_point(b, -0.5),
            line = line_through(c, d), plane = dual_plane(a, 0.6))
end

@testset "Results of NuGApy: linalg" begin
    replay("linalg.toml", LINALG_OPERATIONS, linalg_case; tolerance = 1e-10)
end
