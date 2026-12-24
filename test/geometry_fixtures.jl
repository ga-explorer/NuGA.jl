using NuGA.Geometry
using NuGA.LinAlg: Quaternion, motion

plain(x::CGaBladeComponents) = [Float64(Int(kind(x))); plain(get_vga_attitude(x)); center(x); squared_radius(x)]
plain(x::AffineSubspace) = [origin(x); plain(linear_subspace_base(x))]

const AFFINE_OPERATIONS = Dict{String,Function}(
    "local" => c -> to_local_coordinates(c.s, c.p),
    "project" => c -> project(c.s, c.p),
    "distance" => c -> (distance(c.s, c.p), distance(c.s, c.t), project(c.s, c.p) in c.s, c.p in c.s),
    # The orientation of an intersection is not defined, so its projection matrix is compared.
    "intersection" => c -> (x = intersect(c.s, c.t); x === nothing ? "none" : (origin(x), get_projection_matrix(linear_subspace_base(x)))),
    "moved" => c -> (translate(c.s, c.p), transform(c.s, c.R, c.p)),
    "join" => c -> join(c.s, c.t),
    "clamped" => c -> project_clamped(c.s, c.p, fill(-0.1, c.k), fill(0.1, c.k)),
    "dual" => c -> hodge_dual(c.s),
    "relations" => c -> (is_parallel_to(c.s, c.t), is_orthogonal_to(c.s, c.t), is_parallel_to(c.s, translate(c.s, c.p)), is_orthogonal_to(c.s, hodge_dual(c.s))),
    "points" => c -> project(affine_subspace_from_points(c.e, c.points, c.k), c.p),
)

const MODEL_OPERATIONS = Dict{String,Function}(
    # rigid motions of both models
    "translation" => c -> (translation(c.g, c.p), translation_from_points(c.g, c.p, c.q)),
    "rotation_matrix" => c -> euclidean_rotation(c.g, c.R),
    "rotation_2d" => c -> euclidean_rotation_around_point_2d(c.g, c.p, c.angle),
    "rotation_3d" => c -> euclidean_rotation_around_axis_3d(c.g, c.p, c.q, c.angle),
    "quaternion" => c -> (euclidean_rotation_from_quaternion_3d(c.g, c.quat), euclidean_rotation_from_quaternion_3d(c.g, Quaternion(c.quat...))),
    "screw" => c -> (screw_motion_3d(c.g, c.p, c.q, c.angle, 0.7), screw_motion_3d(c.g, c.p, c.q, 0.0, 0.7), screw_motion_3d(c.g, c.p, c.q, c.angle, 0.0)),
    "dual_quaternion" => c -> motor_from_dual_quaternion_3d(c.g, motion(c.p[1:3], Quaternion(c.quat...))),
    "hyper_plane_reflection" => c -> hyper_plane_reflection(c.g, c.u, 0.6),
    "point_reflection" => c -> point_reflection(c.g, c.p),
    "line_reflection" => c -> line_reflection_3d(c.g, c.p, c.q),
    "glide_reflection" => c -> glide_reflection(c.g, c.u, 0.6, c.p - dot(c.p, c.u) * c.u),
    "align_planes" => c -> Similitude[motor_to_align_planes(c.g, a, 0.6, c.u, -0.4) for a in (c.n > 1 ? (c.v, -c.u) : ())],
    # PGA
    "elements" => c -> (e0(c.g, 2.0), hyper_plane(c.g, c.p, 0.5, 2.0), point(c.g, c.p, 1.5), line(c.g, c.p, c.q, 1.5), direction(c.g, c.p, 1.5),
                        ideal_line(c.g, c.p, 1.5), flat(c.g, c.p, c.attitude, 1.5), euclidean_subspace(c.g, c.attitude),
                        euclidean_subspace(c.g, c.attitude; set_unit_weight = true)),
    "duals" => c -> (dual_point(c.g, c.p, 1.5), dual_hyper_plane(c.g, c.p, 0.5), dual_line(c.g, c.p, c.q), dual_direction(c.g, c.p), dual_flat(c.g, c.p, c.attitude)),
    "flat_from_points" => c -> flat_from_points(c.g, c.points),
    "plucker" => c -> line_from_plucker(c.g, c.p, c.q - dot(c.p, c.q) / dot(c.p, c.p) * c.p, 1.5),
    "reflection" => c -> reflection(c.g, flat(c.g, c.p, c.attitude)),
    "motor" => c -> motor_from_bivector(c.g, line(c.g, c.p, c.q)),
    "motor_log" => c -> bivector_from_motor(c.g, euclidean_rotation_around_axis_3d(c.g, c.p, c.q, 1.1)),
    "screw_log" => c -> bivector_from_motor(c.g, screw_motion_3d(c.g, c.p, c.q, 1.1, 0.5)),
    "interpolate" => c -> motor_interpolate(c.g, translation(c.g, c.p), screw_motion_3d(c.g, c.p, c.q, 1.1, 0.5), 0.3),
    "look_at" => c -> motor_look_at_3d(c.g, c.p, c.q, c.u),
    # CGA
    "basic" => c -> (eo(c.g, 2.0), ei(c.g, 2.0), euclidean_pseudoscalar(c.g, 2.0), point(c.g, c.p, 1.5), ipns_hyper_plane(c.g, c.p, 0.6, 1.5),
                     ipns_hyper_sphere(c.g, c.p, 0.6, 1.5), opns_round_seed(c.g, c.p, 0.6, 1.5), euclidean_subspace(c.g, c.attitude),
                     get_cga_euclidean_part(c.g, opns_flat(c.g, c.p, c.attitude))),
    "from_points" => c -> [f(c.g, c.points) for f in (opns_flat_from_points, ipns_flat_from_points, opns_real_round, ipns_real_round, opns_imaginary_round, ipns_imaginary_round)],
    "from_normal" => c -> ipns_flat_from_normal(c.g, 0.4, c.attitude, 1.5),
    "transversion" => c -> transversion(c.g, c.p),
    "scaling" => c -> (scaling(c.g, 2.5), scaling(c.g, c.p, 0.4), dilation(c.g, 2.5, c.p)),
    "similitude" => c -> [euclidean_similitude(c.g, similitude(c.e, c.M, s)) for s in (1.0, 2.5, -0.7)],
    "inversions" => c -> (origin_reflection(c.g), spherical_inversion(c.g, c.p, 1.3), origin_hyper_plane_reflection(c.g, c.u), musical_isomorphism(c.g)),
    "musical_matrix" => c -> musical_isomorphism_matrix(c.g),
    "circle_reflection" => c -> circle_reflection(c.g, c.p, 9.0, vector(c.e, c.u), 0.3),
    "circular_rotation" => c -> (circular_rotation(c.g, c.p, 90.0, vector(c.e, c.u), 0.3, c.angle), circular_rotation(c.g, c.p, 1.3, c.q, c.angle)),
    "scaled_motion" => c -> (scaled_rigid_body_motion(c.g, 2.5, c.p, c.plane, 0.7, c.angle), pga_rigid_body_motion(c.g, c.p, c.plane, 0.7, c.angle)),
    "loxodromic" => c -> (loxodromic_transformation(c.g, c.p, c.q, 0.8), loxodromic_transformation(c.g, c.p, 1.2, 0.8)),
    "plane_angle" => c -> (euclidean_rotation_from_plane_angle(c.g, c.plane, c.angle), euclidean_rotation_from_plane_angle(c.g, c.p, c.q, c.angle)),
)

const SHAPE_NAMES = ("direction", "flat", "tangent", "round")
const PREDICATES = [["is_direction", "is_flat", "is_tangent", "is_round", "is_round_or_tangent", "is_point_or_hyper_sphere", "is_hyper_plane"];
    ["is_$(e)_$s" for e in ("opns", "ipns") for s in ("direction", "flat", "tangent", "round", "round_or_tangent", "hyper_plane", "hyper_sphere", "point_or_hyper_sphere")]]
call(name, arguments...; options...) = getfield(NuGA.Geometry, Symbol(name))(arguments...; options...)
predicates(c, b) = [call(p, c.g, b) for p in PREDICATES]

# For each encoding and shape: the encoder, all decoders, the conversions and the normalized blade
for e in ("opns", "ipns")
    blade(c, shape) = call("$(e)_$shape", c.g, (shape == "direction" ? () : (c.p,))..., c.attitude, (shape == "round" ? (c.squared_radius,) : ())..., 1.5)
    decode(c, shape, part = "") = call("decode_$(e)_$shape$part", c.g, blade(c, shape))
    for shape in SHAPE_NAMES
        MODEL_OPERATIONS["$(e)_$shape"] = c -> blade(c, shape)
        MODEL_OPERATIONS["$(e)_$(shape)_predicates"] = c -> predicates(c, blade(c, shape))
        for s in (shape, "blade")
            MODEL_OPERATIONS["$(e)_$(shape)_decode_$s"] = c -> call("decode_$(e)_$s", c.g, blade(c, shape))
            MODEL_OPERATIONS["$(e)_$(shape)_parts_$s"] = c -> [call("decode_$(e)_$(s)_$p", c.g, blade(c, shape)) for p in ("vga_attitude", "cga_attitude", "vga_normal", "cga_normal", "weight")]
            MODEL_OPERATIONS["$(e)_$(shape)_normalize_$s"] = c -> [call("normalize_$(e)_$s", c.g, blade(c, shape)), call("normalize_$s", c.g, blade(c, shape))]
        end
        MODEL_OPERATIONS["$(e)_$(shape)_center"] = c -> call("decode_$(e)_blade_center", c.g, blade(c, shape))
        MODEL_OPERATIONS["$(e)_$(shape)_squared_radius"] = c -> call("decode_$(e)_blade_squared_radius", c.g, blade(c, shape))
        for target in SHAPE_NAMES
            target == shape && continue
            MODEL_OPERATIONS["$(e)_$(shape)_to_$target"] = c -> call("$(e)_$(shape)_to_$target", c.g, blade(c, shape),
                (shape == "direction" ? (c.q,) : ())..., (target == "round" ? (0.8,) : ())...)
        end
    end
    for shape in ("flat", "tangent", "round")
        MODEL_OPERATIONS["$(e)_$(shape)_distance"] = c -> call("$(e)_$(shape)_distance_to_point", c.g, blade(c, shape), c.q)
    end
    for shape in ("flat", "round")
        MODEL_OPERATIONS["$(e)_$(shape)_contains"] = c -> [call("$(e)_$(shape)_contains_point", c.g, blade(c, shape), y) for y in (c.q, c.p)]
        MODEL_OPERATIONS["$(e)_$(shape)_simplex"] = c -> (points = decode(c, shape, "_simplex_points"); [norm(a - b) for a in points for b in points])
    end
    MODEL_OPERATIONS["$(e)_flat_probe"] = c -> call("decode_$(e)_blade", c.g, blade(c, "flat"), c.q)
    sphere(c) = e == "ipns" ? ipns_hyper_sphere(c.g, c.p, c.squared_radius, 1.5) : ga_undual(ipns_hyper_sphere(c.g, c.p, c.squared_radius, 1.5))
    plane(c) = e == "ipns" ? ipns_hyper_plane(c.g, c.p, 0.6, 1.5) : ga_undual(ipns_hyper_plane(c.g, c.p, 0.6, 1.5))
    for (name, x) in (("hyper_sphere", sphere), ("hyper_plane", plane))
        MODEL_OPERATIONS["$(e)_$name"] = c -> call("decode_$(e)_$name", c.g, x(c))
        MODEL_OPERATIONS["$(e)_$(name)_parts"] = c -> [call("decode_$(e)_$(name)_$p", c.g, x(c)) for p in ("vga_attitude", "cga_attitude", "vga_normal", "cga_normal", "weight", "center")]
        MODEL_OPERATIONS["$(e)_$(name)_predicates"] = c -> predicates(c, x(c))
    end
    MODEL_OPERATIONS["$(e)_hyper_sphere_radius"] = c -> (call("decode_$(e)_hyper_sphere_squared_radius", c.g, sphere(c)), Tuple(call("decode_$(e)_hyper_sphere_weight_and_center", c.g, sphere(c))))
    MODEL_OPERATIONS["$(e)_components"] = function (c)
        k = decode(c, "round")
        return (signed_radius(k), real_radius(k), is_real_round(k), is_imaginary_round(k), get_weight(k), normalize(k), get_vga_attitude(k; normalize = true),
                get_vga_normal(k; normalize = true), get_cga_normal(k))
    end
    MODEL_OPERATIONS["$(e)_endpoints"] = c -> ((a, b) = get_point_pair_endpoints(decode(c, "round")); (a + b, a * b' + b * a'))
    MODEL_OPERATIONS["$(e)_supporting_points"] = c -> [norm(y - c.p) for y in get_supporting_points(decode(c, "round"), 9)]
end

function geometry_case(inputs)
    n, k = inputs["n"], inputs["k"]
    matrix(name) = reshape(Float64.(inputs[name]), n, :)
    e = EuclideanQuadraticSpace(n)
    g = inputs["model"] == "pga" ? PGaGeometricSpace(n) : inputs["model"] == "canonical" ? CanonicalCGaGeometricSpace(n) : WittCGaGeometricSpace(n)
    p, q, u, v, quat = (Float64.(inputs[x]) for x in ("p", "q", "u", "v", "quat"))
    attitude = subspace(e, matrix("A"), 1.2)
    return (; n, k, e, g, p, q, u, v, quat, attitude, angle = inputs["angle"], squared_radius = inputs["squared_radius"], R = matrix("R"), M = matrix("M"),
            points = matrix("points"), plane = subspace(e, matrix("plane_basis"), -1.0), s = AffineSubspace(p, attitude), t = AffineSubspace(q, subspace(e, matrix("B"))))
end

@testset "Results of NuGApy: geometry" begin
    replay("geometry.toml", merge(MODEL_OPERATIONS, AFFINE_OPERATIONS), geometry_case; tolerance = 1e-9)
end
