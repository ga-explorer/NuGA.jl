# Covariances, the linear Kalman filter, steady states and consistency tests against NuGApy.
using NuGA.Filtering
using NuGA.Filtering: Conditioning, gain, shift, whiten

columns(c, key, n) = isempty(c[key]) ? zeros(n, 0) : Matrix(as_matrix(c[key])')
projector(d) = isempty(d) ? zeros(size(d, 1), size(d, 1)) : (u = svd(d).U; u * u')
square(root) = root * root'
finite(x) = isfinite(x) ? x : -1.0
cases = Dict{String,Function}()

cases["covariance"] = function (c)
    root = as_matrix(c["root"])
    n = size(root, 1)
    p, other = Covariance(root, columns(c, "unknown", n)), Covariance(as_matrix(c["other"]), columns(c, "other_unknown", n))
    mapped, total = propagate(p, as_matrix(c["matrix"])), p + other
    check(c, "deviations", finite.(deviations(p)), 1e-12)
    check(c, "mapped_root", square(mapped.root), 1e-12)
    check(c, "mapped_unknown", projector(mapped.unknown), 1e-12)
    check(c, "sum_root", square(total.root), 1e-12)
    check(c, "sum_unknown", projector(total.unknown), 1e-12)
    check(c, "block", square(p[[2, 1]].root), 1e-12)
    check(c, "joined", square(join_covariances(p, other).root), 1e-12)
    check_result(() -> whitening(p)' * whitening(p), c, "whitening", 1e-10)
    expects(c, "square") && check(c, "square", finite(normalized_square(p, as_floats(c["error"]))), 1e-10)
end
cases["from_matrix"] = c -> check_result(() -> covariance_matrix(covariance_from_matrix(as_matrix(c["matrix"]))), c, "result", 1e-13)
cases["quantile"] = c -> check(c, "result", chi_squared_quantile(c["probability"], c["freedom"]), 1e-12)
cases["consistency"] = function (c)
    r = check_consistency(as_floats(c["squares"]), c["total"] ÷ 40)
    check(c, "result", [r.mean, r.lower, r.upper, r.p_value], 1e-11)
end
cases["conditioning"] = function (c)
    h, e = as_matrix(c["matrix"]), as_floats(c["innovation"])
    m, n = size(h)
    noise = isempty(c["noise"]) ? zeros(m, 0) : as_matrix(c["noise"])
    d = Conditioning(Covariance(as_matrix(c["root"]), columns(c, "unknown", n)), h, Covariance(noise))
    y = whiten(d, e)
    check(c, "square", sum(abs2, y), 1e-9)
    check(c, "freedom", d.rank, 0)
    check(c, "shift", shift(d, e, y), 1e-10)
    check(c, "gain", gain(d), 1e-10)
    check(c, "density", log_likelihood(d, y), 1e-10)
    check(c, "posterior", square(d.posterior.root), 1e-10)
    check(c, "unknown", projector(d.posterior.unknown), 1e-10)
end
cases["filter"] = function (c)
    f, h, q, r = (as_matrix(c[k]) for k in ("matrix", "measurement", "noise", "measurement_noise"))
    k = LinearKalmanFilter(zeros(4), c["unknown"] ? unknown_covariance(4) : as_matrix(c["start"]))
    results = map(c["measured"]) do z
        u = update!(k, [x == 1e99 ? NaN : x for x in z], h, r; gate = 0.999)
        predict!(k, f, q; offset = as_floats(c["offset"]))
        u
    end
    check(c, "squares", normalized_innovation_squared.(results), 1e-8)
    check(c, "freedoms", degrees_of_freedom.(results), 0)
    check(c, "accepted", [u.is_accepted for u in results], 0)
    check(c, "mean", k.mean, 1e-10)
    check(c, "covariance", covariance_matrix(k.covariance), 1e-10)
    check(c, "density", k.log_likelihood, 1e-9)
    path = smooth(k)
    check(c, "path", [g.mean for g in path], 1e-9)
    check(c, "path_covariance", [covariance_matrix(g.covariance) for g in path], 1e-9)
end
cases["geometry"] = function (c)
    k = LinearKalmanFilter(as_floats(c["mean"]), as_matrix(c["covariance"]))
    u = update_as_blade(k, as_floats(c["measured"]), as_matrix(c["matrix"]), as_matrix(c["noise"]))
    check(c, "data", sum(abs2, data_vector(u)), 1e-10)
    check(c, "estimate", estimate(u).mean, 1e-10)
    check(c, "covariance", covariance_matrix(estimate(u).covariance), 1e-10)
    check(c, "density", log_likelihood(u), 1e-10)
    check(c, "weight", abs(weight(u.measurement_blade)), 1e-10)
end
cases["steady"] = function (c)
    f, h, q, r = (as_matrix(c[k]) for k in ("matrix", "measurement", "noise", "measurement_noise"))
    step = FilterStep(f, q, h, r)
    s = steady_state(step)
    check(c, "prediction", square(s.prediction.root), 1e-9)
    check(c, "unknown", projector(s.prediction.unknown), 1e-9)
    check(c, "gain", s.gain, 1e-9)
    check(c, "stable", s.is_stable, 0)
    o = observability(f, h)
    check(c, "observability", o.angles, 1e-10)
    check(c, "observable", is_complete(o), 0)
    check(c, "reachability", reachability(f, as_matrix(c["reach"])).angles, 1e-10)
    one = Matrix(1.0I, size(f))
    expects(c, "five_steps") && check(c, "five_steps", covariance_matrix(covariance_of_blade(apply_steps(step, covariance_blade(one), 5))), 1e-9)
    expects(c, "distance") && check(c, "distance", covariance_distance(s.prediction, one), 1e-9)
end
cases["points"] = function (c)
    g = Gaussian(as_floats(c["mean"]), as_matrix(c["covariance"]))
    f(x) = [x[1]^3 - x[2], sin(x[1]) * x[2], exp(0.2 * x[2])]
    part, u = best_linear_part(f, g; order = c["order"]), map_unscented(f, g; noise = 0.1, center_weight = 0.3)
    check(c, "mean", part.mean, 1e-12)
    check(c, "gain", part.gain, 1e-11)
    check(c, "distortion", covariance_matrix(part.distortion), 1e-11)
    check(c, "covariance", covariance_matrix(part.covariance), 1e-11)
    check(c, "share", linear_share(part), 1e-11)
    check(c, "unscented_mean", u.mean, 1e-10)
    check(c, "unscented", covariance_matrix(u.covariance), 1e-10)
    check(c, "density", log_density(g, zeros(2)), 1e-11)
    check(c, "distance", distance(g, zeros(2)), 1e-11)
    # The exact derivative of the same function
    image = map_gaussian(f, g)
    x = g.mean
    j = [3x[1]^2 -1; cos(x[1])*x[2] sin(x[1]); 0 0.2*exp(0.2 * x[2])]
    @test covariance_matrix(image.covariance) ≈ j * covariance_matrix(g.covariance) * j'
end
run_cases(c -> cases[c.name](c), "linear_filters")

@testset "a correct filter is consistent" begin
    f, h = [1.0 0.1; 0.0 1.0], [1.0 0.0]
    result = simulate(200; seed = 5) do random
        x, k = randn(random, 2), LinearKalmanFilter(zeros(2), 1.0)
        map(1:10) do _
            update!(k, [x[1] + 0.2 * randn(random)], h, 0.04)
            predict!(k, f, [0.0, 0.01])
            x = f * x + [0.0, 0.1 * randn(random)]
            (estimate(k), x)
        end
    end
    @test is_consistent(check_consistency(result, 10; probability = 0.999))
    @test length(mean_errors(result)) == 10
end

@testset "part of an unknown start that no sensor sees yet" begin
    # Two pairs of equal sensors see the first two coordinates. The exact results come from a calculation with 60 digits.
    filter = LinearKalmanFilter(zeros(3), unknown_covariance(3))
    for expected in ([0.025, 0.025, Inf], [0.020840266223, 0.025, 12.2466306156])
        predict!(filter, [1 0.1 0; 0 1 0.1; 0 0 0.9], 0.1)
        update!(filter, zeros(4), [1.0 0 0; 0 1 0; 1 0 0; 0 1 0], 0.05)
        @test all(isapprox.(deviations(filter.covariance) .^ 2, expected; rtol = 1e-10))
    end
end
