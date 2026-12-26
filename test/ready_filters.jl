# The filters for motors, extended poses, moving subspaces and round objects, against NuGApy.
using LinearAlgebra
using NuGA.Calculus, NuGA.Filtering, NuGA.Geometry
import NuGA.Filtering: read_rates, with_rates, move_derivative, start_derivative

matrix_of(g::Gaussian) = covariance_matrix(g.covariance)
mean_parts(x::Tuple) = map(mean_parts, x)
mean_parts(x::Round) = (x.center, x.direction === nothing ? Float64[] : x.direction, x.radius)
mean_parts(x::NuGA.Bivector) = coefficients_matrix(x)
mean_parts(x) = x
gaussian(g::Gaussian) = (mean_parts(g.mean), matrix_of(g))
spread(g::Gaussian) = (mean_parts(g.mean), eigvals(Symmetric(matrix_of(g))))
update_parts(r) = (r.innovation, normalized_innovation_squared(r), r.log_likelihood, r.is_accepted, r.is_converged)
update_scalars(r) = Base.tail(update_parts(r))
rows_of(v) = as_vectors(v)

function motors(c)
    n, group, side = c["n"], Symbol(c["group"]), Symbol(c["side"])
    g = (c["model"] == "pga" ? PGaGeometricSpace : c["model"] == "witt" ? WittCGaGeometricSpace : CanonicalCGaGeometricSpace)(n)
    s = MotorStates(g, group; side)
    k, one = dimension(s), translation(g, zeros(n))
    x, p, velocity = move(s, one, as_floats(c["x0"])), as_matrix(c["p"]), as_floats(c["velocity"])
    start = Gaussian(s, x, p)
    m = MotorMeasurements(s)
    v, u, radii = rows_of(c["v"]), rows_of(c["u"]), as_floats(c["radii"])
    offsets = dot.(v, u)
    r(f, key, tolerance = 1e-7) = check_result(f, c, key, tolerance)
    function run(y, mode = :iterated)
        f = KalmanFilter(start; mode)
        return update_parts(update!(f, y)), gaussian(estimate(f))
    end
    for frame in (:body, :world)
        z = c[string(frame)]
        points, directions, distances, q = rows_of(z["points"]), rows_of(z["directions"]), as_floats(z["planes"]), as_matrix(z["noise"])
        seen = deepcopy(points)
        seen[2][1] = NaN
        q1, q2 = [q zeros(n); zeros(1, n) 0.01], kron(eye2, q)
        made = [
            "points" => measured_points(m, v, seen, q; seen_from = frame), "directions" => measured_directions(m, u, directions, q; seen_from = frame),
            "planes" => measured_planes(m, u, offsets, directions, distances, q1; seen_from = frame),
            "lines" => measured_lines(m, v, u, points, directions, q2; seen_from = frame),
            "spheres" => measured_spheres(m, v, radii, points, as_floats(z["radii"]), q1; seen_from = frame),
            "on_planes" => points_on_planes(m, v, directions, distances, 0.01; points_of = frame === :body ? :world : :body),
        ]
        foreach(((name, y),) -> r(() -> run(y), "$(name)_$frame"), made)
        group === :similarity || r(() -> [run(y, :invariant) for (_, y) in made[1:3]], "invariant_$frame")
        h = KalmanFilter(start)
        predict_velocity!(h, velocity, 0.7, Matrix(0.01I, k, k); frame)
        predict_motion!(h, Gaussian(s, change_versor(s, velocity), 0.1p); frame)
        predict_motion!(h, Gaussian(MotorStates(g, group; side = side === :body ? :world : :body), change_versor(s, velocity), 0.1p); frame)
        update!(h, made[1][2])
        r(() -> gaussian(estimate(h)), "motion_$frame")
        r(() -> gaussian.(smooth(h)), "smooth_$frame")
    end
    r("motor") do
        truth = estimate_of(c, s, x)
        run(measured_motor(m, Gaussian(s, truth, 0.5p)))
    end
end
const eye2 = Matrix(1.0I, 2, 2)
estimate_of(c, s, x) = move(s, x, as_floats(c["d"]))

function poses(c)
    s = ExtendedPoseStates(c["count"]; side = Symbol(c["side"]))
    x = encode_pose(s, as_matrix(c["rotation"]), rows_of(c["vectors"])...)
    d, q, z, marks = as_floats(c["d"]), as_matrix(c["noise"]), rows_of(c["z"]), rows_of(c["marks"])
    y, start, m = move(s, x, d), Gaussian(s, x, as_matrix(c["p"])), ExtendedPoseMeasurements(s)
    r(f, key, tolerance = 1e-8) = expects(c, key) && check_result(f, c, key, tolerance)
    r(() -> decode_pose(s, y), "y")
    r(() -> difference(s, x, y), "difference")
    r(() -> adjoint_matrix(s, x), "adjoint")
    r(() -> commutator_matrix(s, d), "commutator")
    r(() -> move_derivative(s, x, d), "move_derivative")
    r(() -> start_derivative(s, x, d), "start_derivative")
    r(() -> read_rates(s, with_rates(s, x, as_matrix(c["rates"])))[2], "read_rates")
    r(() -> covariance_matrix(covariance_of(s, 0.1, 1:s.count...)), "covariance_of")
    r("inertial_step") do
        y, f, b = inertial_step(s, x, as_floats(c["w"]), as_floats(c["a"]), 0.4, as_floats(c["gravity"]))
        decode_pose(s, y), f, b
    end
    seen = deepcopy(z)
    seen[1][2] = NaN
    made = Dict("velocity" => measured_velocity(m, z[1], q), "velocity_body" => measured_velocity(m, z[1], q; seen_from = :body),
        "position" => measured_position(m, z[1], q; offset = z[2]), "points" => measured_points(m, marks, seen, q), "directions" => measured_directions(m, marks, z, q))
    s.count > 2 && (made["landmarks"] = measured_landmarks(m, 1, z[1], q))
    for (name, y) in made
        r(name, 1e-7) do
            map((:iterated, :invariant)) do mode
                f = KalmanFilter(start; mode)
                update_parts(update!(f, y)), decode_pose(s, estimate(f).mean), matrix_of(estimate(f))
            end
        end
    end
end

function inertial(c)
    f = InertialFilter(as_matrix(c["rotation"]), as_floats(c["velocity"]), as_floats(c["position"]), as_matrix(c["p"]); biases = as_floats(c["biases"]),
        bias_covariance = as_matrix(c["bias_p"]))
    state(g) = (decode_pose(g.states.parts[1], g.mean[1])..., g.mean[2], matrix_of(g))
    sensors, noise, seen = rows_of(c["sensors"]), as_matrix(c["noise"]), rows_of(c["seen"])
    step(i) = predict_inertial!(f, sensors[i][1:3], sensors[i][4:6], 0.1, noise, 1e-6)
    for i in 1:4
        step(i)
        update!(f, measured_position(ExtendedPoseMeasurements(f), c["fixes"][i], 0.01; offset = [0.1, 0, 0.2]))
    end
    update!(f, measured_directions(ExtendedPoseMeasurements(f), rows_of(c["field"]), rows_of(c["field_seen"]), 0.01))
    r(f, key) = check_result(f, c, key, 1e-7)
    r(() -> state(estimate(f)), "estimate")
    r(() -> state.(smooth(f)), "smooth")
    r(() -> gaussian(state_vector(f, 2)), "vector")
    r("with_landmarks") do
        index = [add_landmark!(f, seen[1], 0.02), add_known_landmark!(f, seen[2], 0.03)]
        update!(f, measured_landmarks(ExtendedPoseMeasurements(f), 1:2, seen, 0.01))
        step(1)
        index .- 1, state(estimate(f)), Matrix(pose_parts(f).landmarks'), f.filter.log_likelihood
    end
    r("one_landmark") do
        remove_landmark!(f, 1)
        update!(f, measured_landmarks(ExtendedPoseMeasurements(f), 1, seen[2], 0.01))
        state(estimate(f))
    end
end

function turning(c)
    n, k = c["n"], c["k"]
    e = c["is_euclidean"] ? EuclideanQuadraticSpace(n) : SylvesterQuadraticSpace(as_matrix(c["metric"]))
    s = SubspaceMotionStates(e, k)
    v, vectors = Matrix(as_matrix(c["v"])'), rows_of(c["vectors"])
    m = SubspaceMeasurements(s)
    f = KalmanFilter(Gaussian(s, (subspace(e, v, 1.0), bivector(e, as_matrix(c["w"]))), 0.04))
    steps = [update_scalars(update!(f, measured_vectors(m, vectors[1:2], 0.01)))]
    predict_motion!(f, 0.5; acceleration = 0.2)
    push!(steps, update_scalars(update!(f, measured_subspace(m, subspace(e, -v[:, end:-1:1], 1.0), 0.02))))
    push!(steps, update_scalars(update!(f, measured_vectors(m, vectors[3:4], 0.01))))
    check_result(() -> steps, c, "steps", 1e-7)
    check_result(() -> spread(estimate(f)), c, "estimate", 1e-7)
    check_result(() -> spread.(smooth(f)), c, "smooth", 1e-7)
end

function rounds(c)
    n, k = c["n"], c["k"]
    g = (c["model"] == "witt" ? WittCGaGeometricSpace : CanonicalCGaGeometricSpace)(n)
    s, motors = RoundStates(g, k), MotorStates(g, :similarity)
    e = EuclideanQuadraticSpace(n)
    direction = subspace(e, Matrix(as_matrix(c["direction"])'), 1.0)
    center, change = as_floats(c["center"]), as_floats(c["change"])
    x = Round(center, k == n ? nothing : direction, 1.1)
    r(f, key) = check_result(f, c, key, 1e-7)
    r(() -> mean_parts(decode_round_state(s, opns_round(g, center, direction, 1.21))), "decode")
    r(() -> mean_parts(move(s, x, change)), "moved")
    r(() -> difference(s, x, move(s, x, change)), "difference")
    m, f = RoundMeasurements(s), KalmanFilter(Gaussian(s, x, as_matrix(c["p"])))
    r(() -> (update_scalars(update!(f, measured_round_points(m, rows_of(c["points"])[1:4], 0.01))), spread(estimate(f))), "first")
    predict_round_motion!(f, Gaussian(motors, change_versor(motors, as_floats(c["step"])), as_matrix(c["step_p"])); noise = 1e-4)
    y = Gaussian(s, move(s, estimate(f).mean, change), 0.01)
    r(() -> (update_scalars(update!(f, measured_round(m, y))), spread(estimate(f))), "second")
    r(() -> spread.(smooth(f)), "smooth")
end

run_cases(c -> Dict("motors" => motors, "poses" => poses, "inertial" => inertial, "turning" => turning, "round" => rounds)[c["kind"]](c), "ready_filters")
