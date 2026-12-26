# Robust updates and the estimation of the noise: the values that all ports share, and the properties of the results.

using NuGA.Filtering
using NuGA.Filtering: learner_of
using NuGA.Geometry
using NuGA.Symmetry
using LinearAlgebra: diag, kron

const SHARED = TOML.parsefile(joinpath(@__DIR__, "fixtures", "robust_filters.toml"))
rows_of(x) = permutedims(reduce(hcat, [Float64.(r) for r in x]))
row(x...) = permutedims(collect(Float64, x))
function compare(name, results)
    outputs = SHARED[name]["outputs"]
    @test keys(results) == keys(outputs)
    @testset "$name $key" for key in sort!(collect(keys(outputs)))
        expected = rows_of(outputs[key])
        @test maximum(abs, results[key] - expected) <= 1e-10 * max(1.0, maximum(abs, expected))
    end
end
const LOSSES = ("huber" => HuberLoss(), "student" => StudentTLoss(3))
const POSES = MotorStates(PGaGeometricSpace(3))
motion_of(g) = decode_motion(POSES.model, g.mean)

@testset "shared robust updates" begin
    inputs = Dict(k => rows_of(v) for (k, v) in SHARED["filter-robust"]["inputs"])
    h, r, z = inputs["h"], inputs["r"], vec(inputs["z"])
    start = Gaussian(POSES, change_versor(POSES, vec(inputs["start"])), 1.0)
    step, measure = Gaussian(POSES, start.mean, 1e-3), MotorMeasurements(POSES)
    results = Dict{String,Matrix{Float64}}()
    for (name, loss) in LOSSES
        numbers = Float64[]
        for m in (1, 3, 4)
            for x in (0.5, 20.0)
                push!(numbers, loss_weight(loss, x, m), loss_log_density(loss, x, m))
            end
            push!(numbers, loss_mean_share(loss, m))
        end
        results["$(name)_numbers"] = row(numbers...)
        for (kind, first) in ("known" => Covariance(inputs["root"]), "unknown" => unknown_covariance(3))
            f = LinearKalmanFilter(zeros(3), first)
            result = update!(f, z, h, r; loss, group_size = 2)
            results["$(name)_$(kind)_mean"] = row(f.mean...)
            results["$(name)_$(kind)_covariance"] = covariance_matrix(f.covariance)
            results["$(name)_$(kind)_weights"] = row(result.weights...)
            results["$(name)_$(kind)_likelihood"] = row(result.log_likelihood)
        end
        f = KalmanFilter(start; loss)
        seen = measured_points(measure, inputs["points"]', inputs["seen"]', 0.01)
        first = update!(f, seen)
        predict_motion!(f, step)
        update!(f, seen)
        m = motion_of(estimate(f))
        results["$(name)_rotation"], results["$(name)_translation"] = m.rotation, row(m.translation...)
        results["$(name)_pose_covariance"] = covariance_matrix(estimate(f).covariance)
        results["$(name)_pose_weights"] = row(first.weights...)
        results["$(name)_pose_likelihood"] = row(f.log_likelihood)
        results["$(name)_smooth"] = row(motion_of(smooth(f)[1]).translation...)
    end
    compare("filter-robust", results)
end

@testset "shared noise estimation" begin
    inputs = Dict(k => rows_of(v) for (k, v) in SHARED["noise-estimation"]["inputs"])
    z, one = inputs["z"], [1.0 0.0; 0.0 1.0]
    function run(q, r; options...)
        f = LinearKalmanFilter(zeros(2), unknown_covariance(2))
        for x in eachrow(z)
            predict!(f, 0.9 * one, through(q, inputs["g"]))
            update!(f, collect(x), one, r; options...)
        end
        return f
    end
    create() = NoiseEstimate([0.3 0.1; 0.1 0.2]), NoiseEstimate(2, 0.5; structure = :diagonal)
    results = Dict{String,Matrix{Float64}}()
    for (name, options) in ("normal" => (;), ("$n" => (; loss = l, group_size = 1) for (n, l) in LOSSES)...)
        q, r = create()
        q.is_fixed = r.is_fixed = true
        results["$(name)_score"] = row(run(q, r; options...).noise_learner.score...)
        q, r = create()
        f = run(q, r; options...)
        results["$(name)_process"], results["$(name)_sensor"] = noise_matrix(q), noise_matrix(r)
        results["$(name)_likelihood"] = row(f.log_likelihood)
    end
    q, r = create()
    fit = fit_noise(() -> run(q, r), [q, r])
    results["fit_process"], results["fit_sensor"] = noise_matrix(q), noise_matrix(r)
    results["fit_likelihood"], results["fit_deviations"] = row(fit.log_likelihood), row(variance_deviations(q)..., variance_deviations(r)...)
    points = Matrix(inputs["points"]')
    for mode in (:iterated, :invariant, :unscented)
        q, r = NoiseEstimate(6, 0.01; structure = :scale), NoiseEstimate(3, 0.01; structure = :diagonal, confidence = 2, memory = 30)
        f = KalmanFilter(Gaussian(POSES, change_versor(POSES, zeros(6)), 0.1); mode)
        for k in 0:5
            predict_velocity!(f, change_of(POSES; linear = [0.1, 0, 0]), 1.0, q)
            update!(f, measured_points(MotorMeasurements(POSES), points, points + inputs["seen"][4k+1:4k+4, :]', r))
        end
        results["$(mode)_process"], results["$(mode)_sensor"] = row(noise_matrix(q)[1]), row(diag(noise_matrix(r))...)
        results["$(mode)_translation"] = row(motion_of(estimate(f)).translation...)
    end
    compare("noise-estimation", results)
end

@testset "robust updates of all filters agree" begin
    rng = MersenneTwister(3)
    a, h, r = randn(rng, 3, 3), randn(rng, 6, 3), kron([1.0 0 0; 0 1 0; 0 0 1], [0.04 0.01; 0.01 0.02])
    z = h * [0.2, -0.4, 0.7] + 0.1 * randn(rng, 6)
    z[3] += 4
    for loss in (HuberLoss(), HuberLoss(2.0), StudentTLoss()), prior in (Covariance(a), unknown_covariance(3))
        f = LinearKalmanFilter(zeros(3), prior)
        result = update!(f, z, h, r; loss, group_size = 2)
        w = result.weights
        @test result.is_converged && w[2] < min(w[1], w[3])
        for mode in (:iterated, :single_step, :unscented)
            mode === :unscented && !is_finite(prior) && continue
            g = KalmanFilter(Gaussian(zeros(3), prior); mode, loss)
            other = update!(g, StateMeasurement(x -> h * x, z, r; group_size = 2))
            @test estimate(g).mean ≈ f.mean atol = 1e-8
            @test covariance_matrix(estimate(g).covariance) ≈ covariance_matrix(f.covariance) atol = 1e-8
            @test other.log_likelihood ≈ result.log_likelihood atol = 1e-7
        end
    end
    # A missing number does not move the others to another group.
    lost = [NaN; z[2:end]]
    f, g = LinearKalmanFilter(zeros(3), 1.0), KalmanFilter(Gaussian(zeros(3), 1.0); loss = HuberLoss())
    w = update!(f, lost, h, r; loss = HuberLoss(), group_size = 2).weights
    @test length(w) == 3 && w[2] < 0.5
    update!(g, StateMeasurement(x -> h * x, lost, r; group_size = 2))
    @test estimate(g).mean ≈ f.mean atol = 1e-8
    # Without a loss and a gate for one measurement
    @test update!(g, StateMeasurement(x -> h * x, z, r); loss = nothing).weights === nothing
end

@testset "densities" begin
    # The integral over the numbers of a group is 1.
    for loss in (HuberLoss(), HuberLoss(0.7), StudentTLoss(), StudentTLoss(1.5)), m in (1, 2, 3)
        # With the distance q = u / (1 - u)
        us = ((1:40_000) .- 0.5) ./ 40_000
        area = 2 * pi^(m / 2) / (m == 1 ? sqrt(pi) : m == 2 ? 1.0 : sqrt(pi) / 2)
        total = sum(area * (q = u / (1 - u); q^(m - 1) * exp(loss_log_density(loss, q^2, m)) / (1 - u)^2) for u in us) / 40_000
        @test total ≈ 1 atol = 1e-4
        for s in (0.3, 9.0)
            @test loss_weight(loss, s, m) ≈ (loss_cost(loss, s + 1e-5, m) - loss_cost(loss, s - 1e-5, m)) / 2e-5 rtol = 1e-6
        end
    end
end

@testset "derivatives and fit" begin
    rng = MersenneTwister(1)
    f_matrix, g, h = [1 0.1 0; 0 1 0.1; 0 0 0.9], [0 0; 1 0.2; 0 1.0], [1.0 0 0; 0 1 0; 1 0 0; 0 1 0]
    x, data = zeros(3), Vector{Float64}[]
    for _ in 1:150
        x = f_matrix * x + g * [0.3 * randn(rng), 0.5 * randn(rng)]
        push!(data, h * x + 0.2 * randn(rng, 4))
    end
    data[4][2] = NaN
    data[10] .= NaN
    function run(q, r, count = 150)
        f = LinearKalmanFilter(zeros(3), unknown_covariance(3))
        for z in data[1:count]
            predict!(f, f_matrix, through(q, g))
            update!(f, z, h, r) # two sensors share one estimate
        end
        return f
    end
    fixed(m) = (e = NoiseEstimate(m; structure = :scale); e.is_fixed = true; e)
    a, b, step = [0.1 0.02; 0.02 0.2], [0.05 0; 0 0.03], 1e-5
    score = run(fixed(a), fixed(b), 25).noise_learner.score
    # For one factor of the matrix, the parameter is √n times the relative change.
    slope(density) = (density(1 + step / sqrt(2)) - density(1 - step / sqrt(2))) / 2step
    @test score ≈ [slope(c -> run(fixed(c * a), fixed(b), 25).log_likelihood), slope(c -> run(fixed(a), fixed(c * b), 25).log_likelihood)] rtol = 1e-6
    q, r = NoiseEstimate(2, 1.0), NoiseEstimate(2, 1.0)
    @test fit_noise(() -> run(q, r), [q, r]).is_converged && !q.is_fixed
    for (e, truth) in ((q, [0.09, 0.25]), (r, [0.04, 0.04]))
        @test all(abs.(diag(noise_matrix(e)) - truth) .< 4 * variance_deviations(e))
    end
end

@testset "running estimate with a group" begin
    rng = MersenneTwister(4)
    shift = [0.0 0 1; 1 0 0; 0 1 0]
    truth = fill(0.2, 3, 3) + 0.6 * [1 0 0; 0 1 0; 0 0 1]
    r = NoiseEstimate(3, 3.0; structure = FiniteMatrixGroup("ring", [shift]))
    @test length(r.basis) == 2
    f, x, root = LinearKalmanFilter(zeros(3), 1.0; keep_history = false), zeros(3), cholesky(truth).L
    for _ in 1:800
        x = 0.9 * x + 0.1 * randn(rng, 3)
        predict!(f, Matrix(0.9I, 3, 3), 0.01)
        update!(f, x + root * randn(rng, 3), Matrix(1.0I, 3, 3), r)
    end
    @test noise_matrix(r) ≈ truth atol = 0.35
    @test shift * noise_matrix(r) * shift' ≈ noise_matrix(r)
end

@testset "robust poses and their smoother" begin
    rng = MersenneTwister(0)
    marks = [3.0 -4 1 0; 1 2 -5 4; 2 1 3 -2]
    velocity = change_of(POSES; linear = [0.3, 0, 0.05], angular = [0.05, 0.02, 0.12])
    x = change_versor(POSES, change_of(POSES; linear = [1.0, 2, 0]))
    start = Gaussian(POSES, x, 1e-2)
    filters, errors = (KalmanFilter(start; loss = StudentTLoss()), KalmanFilter(start)), zeros(2)
    for k in 0:11
        x = move(POSES, move(POSES, x, velocity), 0.02 * randn(rng, 6))
        m = decode_motion(POSES.model, x)
        z = m.rotation' * (marks .- m.translation) + 0.05 * randn(rng, 3, 4)
        k % 3 == 0 && (z[:, k%4+1] .+= 4)
        for (i, f) in enumerate(filters)
            predict_velocity!(f, velocity, 1.0, 4e-4)
            result = update!(f, measured_points(MotorMeasurements(POSES), marks, z, 0.0025))
            @test result.is_converged
            i == 1 && k % 3 == 0 && @test result.weights[k%4+1] < 0.1
            errors[i] += sum(abs2, difference(POSES, estimate(f).mean, x))
        end
    end
    @test errors[1] < 0.1 * errors[2]
    # More iterations do not change the smoothed path.
    a, b = smooth(filters[1]), smooth(filters[1]; max_iterations = 200, tolerance = 0)
    @test all(maximum(abs, difference(POSES, p.mean, q.mean)) < 1e-7 for (p, q) in zip(a, b))
    @test maximum(abs, difference(POSES, b[end].mean, estimate(filters[1]).mean)) < 0.05
end

@testset "tracker and inertial filter" begin
    rng = MersenneTwister(2)
    signal(frequency, deviation, wrong, count) = [cospi(2 * (frequency * k / 1000 - p / 3)) + deviation * randn(rng) + (rand(rng) < wrong ? 2 * randn(rng) : 0.0)
                                                  for k in 0:count-1, p in 0:2]
    z, unknown = signal(50.3, 0.02, 0.05, 150), (; frequency_deviation = 1.0)
    trackers = [PolyphaseTracker(1000.0, 50.0; noise = 4e-4, amplitude_noise = 1e-4, unknown..., o...) for o in ((;), (; loss = StudentTLoss(), group_size = 1))]
    foreach(t -> track!(t, z), trackers)
    errors = [abs(tone_frequencies(estimate(t))[1] - 50.3) for t in trackers]
    @test errors[2] < 0.02 && errors[2] < errors[1]
    @test abs(tone_frequencies(smooth(trackers[2])[1])[1] - 50.3) < 0.02

    z, r = signal(50.2, 0.05, 0.0, 100), NoiseEstimate(3, 0.1)
    @test_throws ArgumentError PolyphaseTracker(1000.0, 50.0; noise = r, amplitude_noise = 1e-6, unknown...)
    run() = (t = PolyphaseTracker(1000.0, 50.0; noise = r, amplitude_noise = 1e-6, unknown...); track!(t, z); t)
    @test fit_noise(run, r).is_converged
    @test abs(noise_matrix(r)[1] - 0.0025) < 4 * variance_deviations(r)[1]
    # With a known frequency, the estimate changes with each sample.
    r, q = NoiseEstimate(3, 0.1; structure = :scale), NoiseEstimate(6, 1.0; structure = :scale)
    t = PolyphaseTracker(1000.0, 50.2; noise = r, amplitude_noise = q)
    track!(t, z)
    @test noise_matrix(r)[1] < 0.01 && noise_matrix(q)[1] != 1 && learner_of(t).count > 90

    # The noise of a satellite receiver on a body at rest
    f, r = InertialFilter(Matrix(1.0I, 3, 3), zeros(3), zeros(3), 0.01; bias_covariance = 1e-6), NoiseEstimate(3, 1.0)
    for _ in 1:60
        predict_inertial!(f, zeros(3), [0, 0, 9.80665], 0.1, 1e-6)
        update!(f, measured_position(ExtendedPoseMeasurements(f), 0.2 * randn(rng, 3), r))
    end
    @test all(0.02 .< diag(noise_matrix(r)) .< 0.08)
    add_landmark!(f, [1.0, 0, 0], 0.01)
    @test size(learner_of(f).means, 1) == 18
end

@testset "errors" begin
    start = Gaussian(zeros(2), 1.0)
    @test_throws ArgumentError HuberLoss(0)
    @test_throws ArgumentError StudentTLoss(-1)
    @test_throws ArgumentError KalmanFilter(start; gate = 0.9, loss = HuberLoss())
    f, one = LinearKalmanFilter(zeros(2), 1.0), [1.0 0; 0 1]
    @test_throws ArgumentError update!(f, zeros(2), one, 0.0; loss = HuberLoss())
    @test_throws ArgumentError update!(f, zeros(2), one, [1 0.5; 0.5 1]; loss = HuberLoss(), group_size = 1)
    @test_throws ArgumentError update!(f, zeros(2), one, 1.0; loss = HuberLoss(), group_size = 3)
    @test_throws ArgumentError update!(f, zeros(2), one, NoiseEstimate(3, 1.0))
    @test_throws ArgumentError NoiseEstimate([1.0 2; 2 1])
    @test_throws ArgumentError NoiseEstimate([1.0 0.5; 0.5 1]; structure = :diagonal)
    @test_throws ArgumentError fit_noise(() -> f, NoiseEstimate(1, 1.0))
    group, e = FiniteMatrixGroup("swap", [[0.0 1; 1 0]]), NoiseEstimate(2, 1.0)
    @test_throws ArgumentError predict!(SymmetricKalmanFilter(group, zeros(2), 1.0), one, e)
    @test_throws ArgumentError RotatingFrameFilter(zeros(2), 1.0, one, e, one, 1.0, one, one)
    steady = RotatingFrameFilter(zeros(2), 1.0, one, 0.1, one, 1.0, one, one; uses_steady_gain = true)
    @test_throws ArgumentError update!(steady, zeros(2); loss = HuberLoss())
    turning = RotatingFrameFilter(zeros(2), 1.0, one, 0.1, one, 1.0, frame_rotation(0.3), frame_rotation(0.3))
    @test update!(turning, [30.0, 0]; loss = StudentTLoss()).weights[1] < 0.1
end
