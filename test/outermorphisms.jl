# Linear maps between spaces: identities in every kind of metric, decompositions, generators, cameras, and fits to simulated measurements.

using NuGA.Outermorphisms, NuGA.Geometry, NuGA.Estimation, NuGA.Filtering
using NuGA.Algebra: Algebra, GeometricAlgebra
using NuGA.Calculus: Calculus, SubspaceTangent, VectorTangent, BivectorTangent

near(a, b, tolerance = 1e-10) = norm(a - b) <= tolerance * max(norm(a), norm(b), 1e-300)
near(f::Outermorphism, g::Outermorphism, tolerance = 1e-10) = near(Matrix(f), Matrix(g), tolerance)
near(a::Algebra.Multivector, b::Algebra.Multivector, tolerance = 1e-10) = Algebra.enorm(a - b) <= tolerance * max(Algebra.enorm(a), Algebra.enorm(b))
multi(x) = x isa Bivector ? Algebra.from_bivector(x) : Algebra.from_subspace(x)
definite(rng, n) = (a = randn(rng, n, n); SylvesterQuadraticSpace(Symmetric(a'a + I) |> Matrix))
function indefinite(rng)
    q = Matrix(qr(randn(rng, 4, 4)).Q)
    return SylvesterQuadraticSpace(Matrix(Symmetric(q * Diagonal([0.5, -1.0, 1.5, 2.0]) * q')))
end
spaces(rng) = [EuclideanQuadraticSpace(4), semi_euclidean(2, 2), galilean(4), WittQuadraticSpace(3, 1), indefinite(rng)]

@testset "Maps between $(nameof(typeof(x))) and $(nameof(typeof(y)))" for (x, y) in
        [(s, t) for s in spaces(MersenneTwister(1)) for t in (EuclideanQuadraticSpace(3), minkowski(5), spaces(MersenneTwister(2))[5])]
    rng = MersenneTwister(3)
    m = dimensions(y)
    for a in (randn(rng, m, 4), randn(rng, m, 2) * randn(rng, 2, 4))
        f = Outermorphism(x, y, a)
        @test rank(f) == rank(a) && grade(kernel(f)) == 4 - rank(a) && grade(image(f)) == rank(a)
        u, v = random_vector(x, rng), random_subspace(x, 2, rng)
        # The image of an outer product is the outer product of the images.
        @test near(multi(f(u ∧ v)), multi(f(u) ∧ f(v)), 1e-9) || m < 3 || rank(a) < 3
        @test near(multi(f(v)), f(multi(v)), 1e-9)
        b = random_bivector(x, rng)
        @test near(multi(f(b)), f(multi(b)))
        # Areas from the compound matrix
        plane = basis_matrix(v)
        minors(q) = [det(q[c, :]) for c in sort!([collect(c) for c in NuGA.combinations(size(q, 1), 2)]; by = reverse)]
        @test near(compound_matrix(f, 2) * minors(plane), minors(a * plane), 1e-9)
        if !is_degenerate(x)
            # f(X)·Y = X·f̄(Y)
            w = random_subspace(y, 2, rng)
            @test isapprox(weight(ga_sp(f(v), w)), weight(ga_sp(v, f'(w))); atol = 1e-9)
        end
        # All vectors of the pulled back plane land in the plane.
        plane = random_subspace(y, m - 1, rng)
        back = pull_back(f, plane)
        @test all(c -> norm(f(collect(c)) - basis_matrix(plane) * basis_matrix(plane)' * f(collect(c))) < 1e-9, eachcol(basis_matrix(back)))
    end
end

@testset "Operators in $(nameof(typeof(x)))" for x in spaces(MersenneTwister(4))
    rng = MersenneTwister(5)
    d, e = OuterDerivation(x, 0.3 * randn(rng, 4, 4)), OuterDerivation(x, 0.3 * randn(rng, 4, 4))
    f, g = exp(d), exp(e)
    @test near(f * inv(f), identity_outermorphism(x)) && near(f^3, f * f * f) && near(f^-2, inv(f * f))
    @test near(Matrix(log(f)), Matrix(d)) && near(f^0.5 * f^0.5, f)
    @test near(interpolate(f, g, 0), f) && near(interpolate(f, g, 1), g)
    @test det(f) ≈ exp(tr(d))
    @test near(Matrix(commutator(d + e, d - 2e)), Matrix(-3 * commutator(d, e)))
    @test near(characteristic_coefficients(f), [tr(compound_matrix(f, k)) for k in 0:4])
    @test near(Matrix(adjugate(f) * f), det(f) * Matrix(1.0I, 4, 4))
    @test rank(adjugate(Outermorphism(x, randn(rng, 4, 3) * randn(rng, 3, 4)))) == 1
    @test multi(f(pseudoscalar(x))) ≈ det(f) * multi(pseudoscalar(x))

    # The derivation is the rate of its flow.
    h = 1e-5
    blade, b = subspace(x, randn(rng, 4, 2), 1.7), random_bivector(x, rng)
    @test near(I + compound_matrix(d, 2), I + (compound_matrix(exp(d, h), 2) - compound_matrix(exp(d, -h), 2)) / 2h, 1e-8)
    @test near(d(multi(b)), multi(d(b)))
    rate, numeric = d(multi(blade)), (exp(d, h)(multi(blade)) - exp(d, -h)(multi(blade))) / 2h
    @test near(rate, numeric, 1e-8)
    t = rate_of(d, blade)
    q, n = basis_matrix(blade), only(t.basis_rates)
    column(c) = Algebra.vector(GeometricAlgebra(x), c)
    moving = weight(blade) * (Algebra.op(column(n[:, 1]), column(q[:, 2])) + Algebra.op(column(q[:, 1]), column(n[:, 2])))
    @test near(rate, only(t.weight_rates) * multi(blade) + moving)
    # Tangents
    image = f(t)
    @test near((exp(d, h) * f)(blade) |> multi, multi(f(blade)), 1e-2) && image isa SubspaceTangent
    @test f(VectorTangent(x, [1.0, 2, 3, 4], Matrix(1.0I, 4, 4))).rates ≈ Matrix(f)

    n = randn(rng, 4)
    reflection, projection = hyperplane_reflection(x, n), hyperplane_projection(x, n)
    @test issubset([:involution, :self_adjoint, :isometry, :similitude], classify(reflection)) && !is_rotation(reflection) && !is_projection(reflection)
    @test is_orthogonal_projection(projection) && !is_invertible(projection)
    is_degenerate(x) && continue

    @test near(Matrix(symmetric_part(d)) + Matrix(from_bivector(Outermorphism, skew_bivector(d))), Matrix(d))
    flow = from_bivector(OuterDerivation, skew_bivector(d))
    turn = exp(flow)
    @test generates_isometries(flow)
    @test classify(turn) == [:injective, :surjective, :invertible, :automorphism, :orientation_preserving, :similarity, :isometry, :similitude, :rotation, :normal]
    @test near(Matrix(to_similitude(scaling_outermorphism(x, 2) * turn)), 2 * Matrix(turn))
    @test near(map_dual_subspace(turn, blade) |> multi, multi(turn(blade)))
    stretch = exp(symmetric_part(d))
    polar = polar_decomposition(turn * stretch)
    @test near(polar.isometry, turn, 1e-9) && near(polar.stretch, stretch, 1e-9)

    embedding = subspace_embedding(blade)
    @test is_isometry(embedding)
    @test near(multi(blade), multi(embedding(pseudoscalar(input_space(embedding), magnitude(blade)))))
    @test near(Matrix(restrict(f, blade)), Matrix(f) * Matrix(embedding))
    @test volume_factor(turn, blade) ≈ 1 && volume_factor(stretch) ≈ abs(det(stretch))
    p = subspace_projection(blade)
    @test classify(p) == [:projection, :orthogonal_projection, :self_adjoint, :normal]
    @test near(Matrix(p) + Matrix(subspace_rejection(blade)), Matrix(1.0I, 4, 4)) && near(subspace_reflection(blade)^2, identity_outermorphism(x))
end

@testset "Decompositions of $m × $n matrices" for (m, n) in ((4, 4), (4, 6), (6, 4))
    rng = MersenneTwister(m + 10n)
    x, y, k = definite(rng, n), definite(rng, m), min(m, n)
    f = Outermorphism(x, y, randn(rng, m, n))
    d = svd(f)
    @test near(Matrix(f) * d.input_vectors, d.output_vectors * Diagonal(d.singular_values))
    @test near(d.input_vectors' * metric_matrix(x) * d.input_vectors, Matrix(1.0I, k, k)) && near(d.output_vectors' * metric_matrix(y) * d.output_vectors, Matrix(1.0I, k, k))
    @test cond(f) ≈ (n > m ? Inf : d.singular_values[1] / d.singular_values[k]) && norm(f) == d.singular_values[1]
    @test volume_factor(f, input_subspace(d, 2)) ≈ largest_gain(d, 2) && is_same_span(f(input_subspace(d, 2)), output_subspace(d, 2))
    @test all(volume_factor(f, subspace(x, randn(rng, n, 2))) <= largest_gain(d, 2) for _ in 1:30)
    polar = polar_decomposition(f)
    @test near(polar.isometry * polar.stretch, f) && near(output_stretch(polar) * polar.isometry, f)
    @test is_self_adjoint(polar.stretch) && is_self_adjoint(output_stretch(polar)) && is_isometry(polar.isometry) == (m >= n)
    for r in (2, k)
        g = Outermorphism(x, y, randn(rng, m, r) * randn(rng, r, n))
        p = pinv(g)
        @test near(g * p * g, g) && near(p * g * p, p) && is_orthogonal_projection(g * p) && is_orthogonal_projection(p * g)
    end
    low = low_rank_approximation(f, 2)
    @test rank(low) == 2 && norm(Outermorphism(x, y, Matrix(f) - Matrix(low))) ≈ d.singular_values[3]
    @test_throws ArgumentError low_rank_approximation(f, k + 1)
end

@testset "Special cases" begin
    rng = MersenneTwister(6)
    e2, e3 = EuclideanQuadraticSpace(2), EuclideanQuadraticSpace(3)
    # The metric holds the weights of measurements.
    a, y, w = randn(rng, 6, 2), randn(rng, 6), Diagonal(0.1 .+ rand(rng, 6))
    @test pinv(Outermorphism(e2, SylvesterQuadraticSpace(Matrix(w)), a))(y) ≈ (a' * w * a) \ (a' * w * y)
    swap = Outermorphism(minkowski(2), [0.0 1; 1 0])
    @test_throws ArgumentError polar_decomposition(swap)
    @test_throws ArgumentError polar_decomposition(identity_outermorphism(galilean(3)))
    @test_throws ArgumentError svd(swap)
    q = Matrix(qr(randn(rng, 3, 3)).Q)
    f = Outermorphism(e3, euclidean(CanonicalQuadraticSpace, 3), 2q)
    @test is_automorphism(f) && is_similitude(f) && !is_isometry(f) && base_space(to_similitude(f)) === e3 && near(Matrix(to_similitude(f)), 2q)
    change = change_of_coordinates(minkowski(4), WittQuadraticSpace(3, 1))
    @test is_isometry(change) && !is_automorphism(change) && !is_similitude(change)
    shear = Outermorphism(e2, [1.0 1; 0 1])
    @test try_to_similitude(shear) === nothing
    @test_throws ArgumentError to_similitude(shear)
    diagonal(d...) = Outermorphism(e3, Matrix(Diagonal(Float64[d...])))
    @test near(exp(log(diagonal(-3, -3, 3))), diagonal(-3, -3, 3))
    for g in (diagonal(-1, -2, 1), diagonal(-1, 1, 1), diagonal(1, 1, 0))
        @test_throws ArgumentError log(g)
    end
    s, l = sign_and_log_determinant(scaling_outermorphism(e3, -1e200))
    @test s == -1 && l ≈ 3log(1e200)
    g = Outermorphism(e2, e3, randn(rng, 3, 2))
    @test size(direct_sum([g, g])) == (6, 4)
    z = CanonicalQuadraticSpace([1.0, -1, 1, -1])
    p = identity_outermorphism(minkowski(2))
    @test is_identity(direct_sum([p, p], z, z))
    @test_throws ArgumentError direct_sum([p, p])
    @test_throws DimensionMismatch Outermorphism(e2, e3, randn(2, 3))
    @test_throws DimensionMismatch det(g)
    @test coordinate_selection(e3, [3, 1], e2)([1, 2, 3]) == [3, 1] && coordinate_embedding(e2, [3, 1], e3)([1, 2]) == [2, 0, 1]
    frame = randn(rng, 3, 3)
    @test map_matrix(from_frames(Outermorphism, e3, frame, map_matrix(g)' * frame, e2)) ≈ map_matrix(g)'
    # A map that is nearly singular by its scaling keeps small lengths.
    tiny = Outermorphism(e3, [1.0 0 0; 0 1e-7 0; 0 0 1e-9])
    @test volume_factor(tiny) ≈ 1e-16
end

const CALIBRATION = [800.0 3 320; 0 780 240; 0 0 1]
const TURN = [cos(0.4) 0 sin(0.4); 0 1 0; -sin(0.4) 0 cos(0.4)]
const OFFSET = [0.3, 0.1, 6]
example(name) =
    name == :camera ? (pinhole_camera(PGaGeometricSpace(3), CALIBRATION, TURN, OFFSET), 1.5) :
    name == :homography ? (homography(PGaGeometricSpace(2), [1.1 0.1 30; -0.05 0.9 10; 1e-3 -2e-3 1]), 100.0) :
    (affine_map(PGaGeometricSpace(3), [1 0.2 0; 0.1 -1.5 0.3; 0 0.4 0.8], [1, 2, 3]), 2.0)

@testset "Projective maps" begin
    rng = MersenneTwister(7)
    p3, p2 = PGaGeometricSpace(3), PGaGeometricSpace(2)
    camera, affine = example(:camera)[1], example(:affine)[1]
    a, b = randn(rng, 3), randn(rng, 3)
    h = CALIBRATION * (TURN * a + OFFSET)
    @test camera(a) ≈ h[1:2] / h[3] && depths(camera, a) ≈ h[3]
    @test norm(TURN * center(camera) + OFFSET) < 1e-12
    @test is_same_unoriented_subspace(map_flat(camera, point(p3, a)), point(p2, camera(a), depths(camera, a)))
    line_3d = flat_from_points(p3, [a, b])
    @test is_same_span(map_flat(camera, line_3d), flat_from_points(p2, [camera(a), camera(b)]))
    @test is_same_span(map_dual_flat(camera, hodge_dual(line_3d)), hodge_dual(flat_from_points(p2, [camera(a), camera(b)])))
    # The plane of an image line contains the line.
    plane = pull_back_flat(camera, map_flat(camera, line_3d))
    @test all(x -> abs(dot(basis_matrix(plane), [x; 1])) < 1e-9 || abs(dot(basis_matrix(plane), [x; -1])) < 1e-9, (a, b, center(camera)))
    k = camera_parameters(camera)
    @test k.calibration ≈ CALIBRATION && k.rotation ≈ TURN && k.translation ≈ OFFSET
    @test Matrix(linear_part(affine)) ≈ Matrix(affine)[1:3, 1:3] && try_to_motor(affine) === nothing
    @test_throws ArgumentError linear_part(camera)
    motor = translation(p3, OFFSET) * euclidean_rotation(p3, TURN)
    map = motor_map(p3, motor)
    @test map(a) ≈ TURN * a + OFFSET && Matrix(try_to_motor(map)) ≈ Matrix(motor)
    half = interpolate(affine_map(p3), map, 0.5)
    @test is_affine(half) && Matrix(half * half) ≈ Matrix(map)
    @test (inv(affine) * affine)(a) ≈ a && (camera ∘ map)(a) ≈ camera(map(a))
end

function simulate(rng, name, count, noise, wrong = 0)
    f, size = example(name)
    x = size * (2rand(rng, dimensions(input_space(f)), count) .- 1)
    y = f(x)
    y += noise * randn(rng, Base.size(y)...)
    y[:, 1:wrong] += 60noise * (2rand(rng, Base.size(y, 1), wrong) .- 1)
    return x, y
end
fit(name; options...) = (f = example(name)[1]; fit_projective_map(input_space(f), output_space(f); is_affine = is_affine(f), options...))
unit(a) = a / norm(a)

@testset "Fits: $name" for name in (:camera, :homography, :affine)
    rng = MersenneTwister(8)
    f, size = example(name)
    x, y = simulate(rng, name, 12, 0.0)
    result = fit(name; points = x => y)
    @test result.is_converged && near(unit(map_matrix(result.map)), unit(map_matrix(f)))
    if name != :affine
        ends = [(size * randn(rng, Base.size(x, 1)) / 2, size * randn(rng, Base.size(x, 1)) / 2) for _ in 1:12]
        seen = [(f(a) - 0.2 * (f(b) - f(a)), f(a) + 0.7 * (f(b) - f(a))) for (a, b) in ends]
        @test near(unit(map_matrix(fit(name; lines = ends => seen).map)), unit(map_matrix(f)), 1e-9)
    end
    # The covariance agrees with the errors: the mean square per number is 1. With a loss it is an approximation.
    for loss in (nothing, StudentTLoss())
        squares, sigma, runs = 0.0, 0.0, 40
        for _ in 1:runs
            x, y = simulate(rng, name, 40, 0.01, loss === nothing ? 0 : 12)
            r = fit(name; points = x => y, loss, start_count = 60)
            point = fill(0.3 * size, Base.size(x, 1))
            e = r.map(point) - f(point)
            squares += dot(e, point_covariance(r, point) \ e) / length(e) / runs
            sigma += r.standard_deviation / runs
            loss === nothing || @test minimum(r.weights[1:12]) < 0.5
        end
        @test 0.6 < squares < 1.7 && 0.0065 < sigma < 0.0135
    end
end

@testset "Fits of linear maps and errors" begin
    rng = MersenneTwister(9)
    x, y = simulate(rng, :homography, 4, 0.1)
    r = fit(:homography; points = x => y)
    @test fit_error(r) < 1e-9 && isnan(r.standard_deviation)
    @test_throws ArgumentError fit(:homography; points = x[:, 1:3] => y[:, 1:3])
    flat_points = [randn(rng, 2, 12); ones(1, 12)]
    @test_throws ArgumentError fit(:camera; points = flat_points => example(:camera)[1](flat_points))
    x = randn(rng, 3, 9)
    y = randn(rng, 2, 3) * x + 0.01 * randn(rng, 2, 9)
    r = fit_outermorphism(EuclideanQuadraticSpace(3), x, y, EuclideanQuadraticSpace(2))
    @test map_matrix(r.map) ≈ y / x && r.covariance ≈ kron(Matrix(1.0I, 2, 2), inv(x * x')) * fit_error(r)^2 / 12
end

@testset "Camera measurements, seen from the $frame" for frame in (:body, :world)
    rng = MersenneTwister(10)
    p = PGaGeometricSpace(3)
    s = MotorStates(p)
    pose = Calculus.move(s, identity_similitude(galilean_space_base(p)), [0.3, -0.2, 0.25, 0.4, -0.1, 0.2])
    m, motion = MotorMeasurements(s), decode_motion(p, pose)
    r, t = motion.rotation, motion.translation
    seen(x) = frame == :body ? r' * (x .- t) : r * x .+ t
    x, d = 3rand(rng, 3, 8) .- 1.5, randn(rng, 3, 8)
    camera = pinhole_camera(p, CALIBRATION, TURN, [0, 0, 7])
    starts, ends = camera(seen(x)), camera(seen(x + d))
    for k in (measured_camera_points(m, camera, x, starts .+ 5, 1.0; seen_from = frame),
              measured_camera_lines(m, camera, x, d, starts .+ 5, ends .+ 3, 1.0; seen_from = frame))
        residual(y) = NuGA.Filtering.linearize(k, s, y)[1]
        rates, h = NuGA.Filtering.linearize(k, s, pose)[2], 1e-6
        numeric = reduce(hcat, [(residual(Calculus.move(s, pose, -h * e)) - residual(Calculus.move(s, pose, h * e))) / 2h for e in eachcol(Matrix(1.0I, 6, 6))])
        @test near(rates, numeric, 1e-7)
    end
    # Exact image points have no residual, wherever they are on the line.
    exact = measured_camera_lines(m, camera, x, d, camera(seen(x + 0.3d)), camera(seen(x - 0.2d)), 1.0; seen_from = frame)
    @test maximum(abs, NuGA.Filtering.linearize(exact, s, pose)[1]) < 1e-8
    frame == :world && continue
    for loss in (nothing, HuberLoss())
        points = starts + 0.5 * randn(rng, 2, 8)
        loss === nothing || (points[:, 1] .+= 150)    # a wrong match
        k = KalmanFilter(Gaussian(s, identity_similitude(galilean_space_base(p)), 0.5 * Matrix(1.0I, 6, 6)); loss)
        update!(k, measured_camera_points(m, camera, x, points, 0.25))
        update!(k, measured_camera_lines(m, camera, x, d, starts + 0.5 * randn(rng, 2, 8), ends + 0.5 * randn(rng, 2, 8), 0.25))
        error = NuGA.Filtering.difference(s, pose, estimate(k).mean)
        @test maximum(abs, error) < 0.02 && all(abs.(error) .<= 5 * sqrt.(diag(covariance_matrix(estimate(k).covariance))))
    end
end

@testset "The reduced Clarke transform for $n phases" for n in (3, 5, 6)
    using NuGA.Symmetry: ClarkeTransform, plane_outermorphism
    rng, clarke = MersenneTwister(n), ClarkeTransform(n)
    f, x = plane_outermorphism(clarke), EuclideanQuadraticSpace(n)
    u, i = randn(rng, n), randn(rng, n)
    @test rank(f) == 2clarke.pair_count
    @test coefficients_matrix(f(bivector_from_outer_product(x, u, i))) ≈ f(u) * f(i)' - f(i) * f(u)'
    @test map_matrix(plane_outermorphism(clarke, 1)) == clarke.matrix[2:3, :]
    @test covariance_matrix(propagate(covariance(2.0, n), f)) ≈ 2 * Matrix(1.0I, size(f, 1), size(f, 1))
    @test_throws ArgumentError plane_outermorphism(clarke, [1, 1])
end
