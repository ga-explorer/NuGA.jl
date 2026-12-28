# Equations, means, distances, observers, time-dependent flows and covariances of outermorphisms.

using NuGA.Outermorphisms, NuGA.Estimation, NuGA.Filtering, NuGA.Geometry

near(a, b, tolerance = 1e-10) = norm(a - b) <= tolerance * max(norm(a), norm(b), 1e-300)
near(f::Outermorphism, g::Outermorphism, tolerance = 1e-10) = near(Matrix(f), Matrix(g), tolerance)
definite(rng, n) = (a = randn(rng, n, n); SylvesterQuadraticSpace(Symmetric(a'a + I) |> Matrix))
derivation(rng, space, size = 0.3) = OuterDerivation(space, size * randn(rng, dimensions(space), dimensions(space)))
turn(d) = exp(from_bivector(OuterDerivation, skew_bivector(d)))

@testset "Linear equations" begin
    rng = MersenneTwister(1)
    f = random_outermorphism(rng, EuclideanQuadraticSpace(5), 1e-8 .^ range(0, 1; length = 5))
    a, y = Matrix(f), randn(rng, 5)
    x, exact = solve(f, y), Float64.(big.(a) \ big.(y))
    @test norm(x - exact) <= 20 * eps() * 1e8 * norm(exact)
    @test maximum(abs, a * x - y) <= 50 * eps() * maximum(abs.(a) * abs.(x))
    @test near(f \ [y 2y], [x 2x])
    @test_throws ArgumentError subspace_projection(subspace(EuclideanQuadraticSpace(3), [1, 0, 0])) \ ones(3)
    @test_throws DimensionMismatch f \ ones(4)
    for (m, n, k) in ((6, 3, 3), (3, 6, 3), (5, 5, 3))
        x, y = definite(rng, n), definite(rng, m)
        f = Outermorphism(x, y, randn(rng, m, k) * randn(rng, k, n))
        b = randn(rng, m)
        @test near(solve_least_squares(f, b), pseudoinverse(f)(b))
    end
end

@testset "Gains, distances and orders" begin
    rng = MersenneTwister(2)
    x, y = definite(rng, 4), definite(rng, 6)
    f = random_outermorphism(rng, x, [5, 3, 2, 0.5], y)
    @test [smallest_gain(svd(f), k) for k in 0:4] ≈ [1, 0.5, 1, 3, 15]
    @test [condition_number(f, k) for k in 0:4] ≈ [1, 10, 15, 10, 1]
    @test smallest_gain(svd(f')) == 0 && condition_number(f', 2) == Inf && distance_to_isometry(f') == Inf
    g = random_outermorphism(rng, x, [4, 2, 1, 0.25])
    @test distance_to_isometry(g) ≈ distance_to_isometry(inv(g)) ≈ 3log(2)
    @test abs(det(volume_preserving_part(g))) ≈ 1
    e = EuclideanQuadraticSpace(4)
    shift, change = Outermorphism(e, circshift(Matrix(1.0I, 4, 4), 1)), Outermorphism(e, WittQuadraticSpace(3, 1), randn(rng, 4, 4))
    @test get_order(shift) == 4 && get_order(conjugate_by(shift, change)) == 4 && get_order(shift, 3) === nothing
    @test !is_finite_order(Outermorphism(EuclideanQuadraticSpace(2), [1 1; 0 1]))    # the only eigenvalue of a shear is 1
end

@testset "Means in $(nameof(typeof(space)))" for space in (WittQuadraticSpace(3, 1), galilean(4), definite(MersenneTwister(3), 4))
    rng, w = MersenneTwister(4), [1, 2, 0.5, 1.5]
    drawers = Any[size -> exp(derivation(rng, space, size))]
    is_degenerate(space) || push!(drawers, size -> scaling_outermorphism(space, 1 + size * rand(rng)) * turn(derivation(rng, space, size)))
    for draw in drawers
        maps, change = [draw(0.15) for _ in w], draw(0.4)
        m = mean_map(maps; weights = w)
        @test norm(sum(w[i] * map_matrix(to_outermorphism(log(inv(m) * maps[i]))) for i in 1:4)) < 1e-10
        @test is_similitude(m) == is_similitude(maps[1])
        @test near(mean_map(reverse(maps); weights = reverse(w)), m)
        @test near(mean_map([change * f for f in maps]; weights = w), change * m)
        @test near(mean_map([f * change for f in maps]; weights = w), m * change)
    end
    @test_throws ArgumentError mean_map([identity_outermorphism(space), Outermorphism(space, Diagonal([-1.0, 1, 1, 1]))])
    @test_throws ArgumentError mean_map([identity_outermorphism(space)]; weights = [1, 1])
end

@testset "Boosts and rotations" for (space, time) in ((from_signature(3, 1, 0), 4), (from_signature(1, 3, 0), 1))
    rng = MersenneTwister(5)
    f, sign = turn(derivation(rng, space)), get_metric_matrix_diagonal(space)[time]
    axis = [Float64(i == time) for i in 1:4]
    p = boost_and_rotation(f, 2axis + 0.3randn(rng, 4))
    u = p.observer
    @test near(p.boost * p.rotation, f) && near(p.rotation(u), u) && near(p.boost(u), f(u))
    @test near(exp(from_bivector(OuterDerivation, p.bivector)), p.boost)
    @test sign * inner_product(space, u, f(u)) ≈ cosh(p.rapidity)
    @test -sign * inner_product(space, p.velocity, p.velocity) ≈ tanh(p.rapidity)^2
    @test boost_and_rotation(identity_outermorphism(space), axis).rapidity == 0
    @test_throws ArgumentError boost_and_rotation(f, circshift(axis, 1))
    @test_throws ArgumentError boost_and_rotation(scaling_outermorphism(space, -1), axis)
end

@testset "Time-dependent flows" begin
    rng, space = MersenneTwister(6), galilean(3)
    a, b, c = (derivation(rng, space, 1.0) for _ in 1:3)
    generator(t) = sin(2t) * a + cos(t) * b + t^2 * c
    exact = magnus_exp(generator, 0, 1, 1024)
    gap(f) = norm(Matrix(f) - Matrix(exact))
    e = [gap(magnus_exp(generator, 0, 1, n)) for n in (16, 32, 64)]
    @test e[3] < 1e-5 && all(e[1:2] .> 13 .* e[2:3])
    samples(n) = (t = range(0, 1; length = n + 1); magnus_exp(t, generator.(t)))
    @test gap(samples(64)) < 1e-4 && gap(samples(32)) > 10gap(samples(64))
    @test near(magnus_exp(t -> a, 1, 3), exp(a, 2))
    @test_throws ArgumentError magnus_exp([0.0, 0.0], [a, b])
end

@testset "The derivatives of an inertial step with slopes" begin
    rng = MersenneTwister(7)
    s = ExtendedPoseStates(3)
    x, w, a, slopes = change_versor(s, randn(rng, dimension(s))), randn(rng, 3), 5randn(rng, 3), (8randn(rng, 3), 20randn(rng, 3))
    step(x, w, a) = inertial_step(s, x, w, a, 0.2, [0, 0, -9.81], slopes)
    y, f, g = step(x, w, a)
    gap(z) = NuGA.Filtering.difference(s, y, z[1])
    derivative(h, n) = reduce(hcat, [(h(1e-6e) - h(-1e-6e)) / 2e-6 for e in eachcol(Matrix(1.0I, n, n))])
    @test norm(f - derivative(d -> gap(step(NuGA.Filtering.move(s, x, d), w, a)), dimension(s))) < 1e-7
    @test norm(g - derivative(d -> gap(step(x, w + d[1:3], a + d[4:6])), 6)) < 1e-7
end

@testset "The covariance of the image of a blade" begin
    rng = MersenneTwister(8)
    x, y = definite(rng, 4), definite(rng, 3)
    a, source, blade = randn(rng, 3, 4), randn(rng, 4, 30), subspace(x, randn(rng, 4, 2), 1.3)
    states, root, image = SubspaceStates(x, 2), 0.004randn(rng, 4, 4), Outermorphism(x, y, a)(blade)
    squares = map(1:2000) do _
        fit = fit_outermorphism(x, source, a * source + 0.01randn(rng, 3, 30), y; standard_deviation = 0.01)
        seen = NuGA.Filtering.move(states, blade, root * randn(rng, 4))
        [distance(subspace_covariance(fit, seen, root * root'), image)^2, distance(subspace_covariance(fit, blade), image)^2] / 2
    end
    @test all(0.9 .< sum(squares) / 2000 .< 1.1)
    p = PGaGeometricSpace(3)
    camera = pinhole_camera(p, [800 0 320; 0 780 240; 0 0 1], nothing, [0, 0, 7])
    points = randn(rng, 3, 20)
    fit = fit_projective_map(p, PGaGeometricSpace(2); points = points => map_points(camera, points) + randn(rng, 2, 20) / 2)
    lift(x) = [x; ones(1, size(x, 2))]
    line = subspace_covariance(fit, subspace(EuclideanQuadraticSpace(4), lift(points[:, 1:2])))
    @test distance(line, subspace(EuclideanQuadraticSpace(3), lift(map_points(camera, points[:, 1:2])))) < 5
end
