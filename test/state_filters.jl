# The state spaces, and the Kalman filter for versors, subspaces, products of states and nonlinear functions, against NuGApy.
using NuGA.Calculus, NuGA.Estimation, NuGA.Filtering, NuGA.Geometry
import NuGA.Filtering: with_rates, read_rates, move_derivative, start_derivative

const F = NuGA.Filtering
matrix_of(g::Gaussian) = covariance_matrix(g.covariance)
gaussian(g::Gaussian) = (g.mean, matrix_of(g))
update_parts(r) = (r.innovation, normalized_innovation_squared(r), r.log_likelihood, r.is_accepted, r.is_converged)
update_scalars(r) = Base.tail(update_parts(r))

function versors(c)
    n, model, group, side = c["n"], c["model"], Symbol(c["group"]), Symbol(c["side"])
    if model == "euclidean"
        s = VersorStates(EuclideanQuadraticSpace(n); side)
        one = identity_similitude(s.space)
    else
        g = (model == "pga" ? PGaGeometricSpace : model == "witt" ? WittCGaGeometricSpace : CanonicalCGaGeometricSpace)(n)
        s = MotorStates(g, group; side)
        one = translation(g, zeros(n))
    end
    k = dimension(s)
    x0, d, d2 = (as_floats(c[key]) for key in ("x0", "d", "d2"))
    p, p2, rates = (as_matrix(c[key]) for key in ("p", "p2", "rates"))
    x = move(s, one, x0)
    y = move(s, x, d)
    a, b = Gaussian(s, x, p), Gaussian(s, move(s, x, d2), p2)
    r(f, key, tolerance = 1e-9) = expects(c, key) && check_result(f, c, key, tolerance)
    r(() -> x, "x")
    r(() -> y, "y")
    r(() -> difference(s, x, y), "difference")
    r(() -> adjoint_matrix(s, x), "adjoint")
    r(() -> commutator_matrix(s, d), "commutator")
    r(() -> move_derivative(s, x, d), "move_derivative")
    r(() -> start_derivative(s, x, d), "start_derivative")
    r(() -> with_rates(s, x, rates), "with_rates")
    r(() -> read_rates(s, with_rates(s, x, rates))[2], "read_rates")
    r(() -> gaussian(with_side(a, side === :body ? :world : :body)), "other_side")
    r(() -> gaussian(compose(a, b)), "compose")
    r(() -> gaussian(inv(a)), "inverse")
    r(() -> gaussian(fuse(a, b)), "fuse", 1e-7)
    r(() -> log_density(a, y), "log_density")
    r(() -> gaussian(moved(a, d)), "moved")
    model == "euclidean" && return
    v, z, body = as_vectors(c["v"]), as_vectors(c["z"]), as_vectors(c["body"])
    z[2][1] = NaN
    noise, q = as_matrix(c["noise"]), as_matrix(c["q"])
    function image(t, u)
        G = GeometryCalculus(g, t isa SimilitudeTangent ? t : k)
        if t isa SimilitudeTangent
            y = map_subspace(t, point(g, u))
            return model == "pga" ? decode_point(G, y) : decode_ipns_hyper_sphere_center_and_squared_radius(G, y).center
        end
        y = map_subspace(t, point(g, u))
        return model == "pga" ? decode_point(g, y) : decode_ipns_hyper_sphere_center_and_squared_radius(g, y).center
    end
    known = group !== :similarity
    landmark(i) = StateMeasurement(t -> image(t, v[i]), z[i], noise; invariant_side = known ? :world : nothing)
    seen(i) = StateMeasurement(t -> image(get_inverse(t), v[i]), body[i], noise; invariant_side = known ? :body : nothing)
    step = change_versor(s, d2)
    function run(mode)
        f = KalmanFilter(a; mode)
        results = [update_parts(update!(f, seen(1))), update_parts(update!(f, landmark(2)))]
        predict!(f, t -> compose(t, step), q)
        push!(results, update_parts(update!(f, landmark(3); gate = 0.999999)))
        return f, (results, gaussian(estimate(f)), f.log_likelihood)
    end
    for mode in (:iterated, :single_step, :invariant, :unscented, :quadrature)
        r(() -> run(mode)[2], string(mode), 1e-7)
    end
    f = run(:iterated)[1]
    r(() -> gaussian.(smooth(f)), "smooth", 1e-7)
    r(() -> gaussian.(smooth(f; max_iterations = 0)), "backward", 1e-7)
    r("unscented_step", 1e-7) do
        f = KalmanFilter(a)
        predict!(f, t -> compose(t, step), q; unscented = true)
        update!(f, landmark(1))
        gaussian.(smooth(f))
    end
    r("unknown_start", 1e-6) do
        f = KalmanFilter(Gaussian(s, x, unknown_covariance(k)))
        truth = move(s, x, 0.5d)
        foreach(i -> update!(f, StateMeasurement(t -> image(t, v[i]), image(truth, v[i]), noise)), (1, 3, 4))
        gaussian(estimate(f))
    end
    r("exact", 1e-7) do
        f = KalmanFilter(a)
        update!(f, StateMeasurement(t -> image(t, v[1]), image(move(s, x, 0.1d), v[1]), 0.0))
        gaussian(estimate(f))
    end
    r("prior_fit", 1e-7) do
        fit = TransformationFit(g, group; prior = with_side(a, :body))
        q = fit_points(fit, v[[1, 3, 4]], z[[1, 3, 4]]; weights = [30.0, 30.0, 30.0])
        (q.transformation, q.residuals)
    end
    below = [i == j + 1 ? 1.0 : 0.0 for i in 1:n, j in 1:n]
    r(() -> change_of(s; linear = group === :rotation ? nothing : 1.0:n, angular = group === :translation ? nothing : below - below',
            scale = group === :similarity ? 0.3 : 0.0), "change_of")
    r(() -> parts(velocity_of(s, d)), "velocity_of")
    r(() -> covariance_matrix(covariance_of(s; linear = 0.5, angular = group === :translation ? 0.0 : 0.2, scale = 0.1)), "covariance_of")
end
parts(v::RigidVelocity) = (v.linear, v.angular, v.scale)

function subspaces(c)
    n, k = c["n"], c["k"]
    e = c["is_euclidean"] ? EuclideanQuadraticSpace(n) : SylvesterQuadraticSpace(as_matrix(c["metric"]))
    s = SubspaceStates(e, k)
    u, m = as_floats(c["u"]), metric_matrix(e)
    b = [bivector(e, as_matrix(w)) for w in c["w"]]
    x = subspace(e, Matrix(as_matrix(c["v"])'), 1.0)
    y = aligned(s, subspace(e, Matrix(as_matrix(c["v2"])'), 1.0), x)
    spread(g) = (g.mean, eigvals(Symmetric(matrix_of(g))))
    r(f, key, tolerance = 1e-8) = check_result(f, c, key, tolerance)
    way = change_coordinates(s, x, b[1])
    r(() -> move(s, x, way), "move")
    r(() -> spread(moved(Gaussian(s, x, 0.04), way)), "transported")
    r(() -> NuGA.distance(Gaussian(s, x, 0.04), y), "distance")
    f = KalmanFilter(Gaussian(s, x, 0.04))
    steps = [update_scalars(update!(f, StateMeasurement(identity, Gaussian(s, y, 0.02))))]
    along(v::VectorTangent) = inner_product(v, VectorTangent(e, u, zeros(n, dimension(s))))
    along(v) = v' * m * u
    turn = exp(b[2])
    predict!(f, t -> map_subspace(turn, t), 0.01)
    push!(steps, update_scalars(update!(f, StateMeasurement(t -> along(project_vector(t, u)), c["number"], 0.01))))
    r(() -> steps, "steps", 1e-7)
    r(() -> spread(estimate(f)), "estimate", 1e-7)
    r(() -> spread.(smooth(f)), "smooth", 1e-7)
    ms = SubspaceMotionStates(e, k)
    h = KalmanFilter(Gaussian(ms, (x, b[2]), 0.05))
    glide((blade, velocity)) = (geodesic_exponential(blade, velocity * 0.5), parallel_transport(blade, velocity * 0.5, velocity))
    target = move(s, x, change_coordinates(s, x, b[2]) * 0.5)
    predict!(h, glide, 0.01)
    r(() -> [update_scalars(update!(h, StateMeasurement(t -> aligned(s, t[1], target), Gaussian(s, aligned(s, y, target), 0.02))))], "motion_steps", 1e-7)
    r(() -> [(g.mean[1], coefficients_matrix(g.mean[2]), eigvals(Symmetric(matrix_of(g)))) for g in smooth(h)], "motion", 1e-7)
end

function mixed(c)
    g = PGaGeometricSpace(2)
    states = ProductStates(MotorStates(g), VectorStates(2))
    marks, z = as_vectors(c["marks"]), as_vectors(c["z"])
    x = move(states.parts[1], translation(g, zeros(2)), as_floats(c["x0"]))
    f = KalmanFilter(Gaussian(states, (x, as_floats(c["bias"])), as_matrix(c["p"])))
    position(t::SimilitudeTangent, u) = decode_point(GeometryCalculus(g, t), map_subspace(t, point(g, u)))
    position(t, u) = decode_point(g, map_subspace(t, point(g, u)))
    shifted(i) = t -> position(t[1], marks[i]) + t[2]
    steps = [update_parts(update!(f, StateMeasurement(shifted(i), z[i], 0.05))) for i in 1:3]
    predict!(f, identity, 0.02)
    push!(steps, update_parts(update!(f, StateMeasurement(shifted(1), z[2], 0.05))))
    r(f, key, tolerance = 1e-7) = check_result(f, c, key, tolerance)
    r(() -> steps, "product_steps")
    r(() -> (estimate(f).mean..., matrix_of(estimate(f))), "product")
    r(() -> [(e.mean..., matrix_of(e)) for e in smooth(f)], "product_smooth")
    start = Gaussian(as_floats(c["polar_start"]), as_matrix(c["polar_p"]))
    polar(t) = [sqrt(t[1] * t[1] + t[2] * t[2]), atan(t[2], t[1])]
    step(t::VectorTangent) = VectorTangent(t.space, [t[1] + t[3] * 0.5, t[2] + t[3] * t[3] * 0.1, t[3] * 0.9])
    step(t) = [t[1] + 0.5t[3], t[2] + 0.1t[3]^2, 0.9t[3]]
    noise = [0.01, 0.001]
    for mode in (:iterated, :single_step, :unscented, :quadrature)
        r(string(mode)) do
            h = KalmanFilter(start; mode)
            steps = [update_parts(update!(h, StateMeasurement(polar, [2.4, 0.6], noise)))]
            predict!(h, step, 0.01)
            push!(steps, update_parts(update!(h, StateMeasurement(polar, [9.0, -2.0], noise); gate = 0.999)))
            push!(steps, update_parts(update!(h, StateMeasurement(polar, [2.6, NaN], noise))))
            (steps, gaussian(estimate(h)), gaussian.(smooth(h)))
        end
    end
    r("quadrature_step") do
        h = KalmanFilter(start)
        predict!(h, step, 0.01; quadrature_order = 4)
        gaussian(estimate(h))
    end
    r(() -> gaussian(map_gaussian(polar, start)), "map_gaussian")
    r(() -> gaussian(map_unscented(polar, start)), "map_unscented")
    r(() -> gaussian(map_quadrature(polar, start; order = 4)), "map_quadrature")
end

run_cases(c -> (c["kind"] == "versors" ? versors : c["kind"] == "subspaces" ? subspaces : mixed)(c), "state_filters")
