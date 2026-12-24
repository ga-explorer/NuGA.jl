# The parts of the interface that the comparisons with other libraries do not reach: text, printing, errors, types.

using NuGA.Validations

@testset "Interface" begin
    s = minkowski(5)
    a = subspace(s, [1 2; 0 1.5; 0.25 0; 3 1; 0 2], 2.0)

    @testset "File names" begin
        # Windows and macOS do not distinguish upper and lower case, so two names may not differ in case only.
        root = pkgdir(NuGA)
        paths = [lowercase(relpath(joinpath(folder, name), root)) for (folder, dirs, files) in walkdir(root) for name in [dirs; files]]
        @test allunique(paths)
    end

    @testset "Text of blades" begin
        @test to_ga_text(a) == "3 <1,2> - <1,3> - 10 <1,4> + 4 <1,5> - 0.75 <2,3> - 9 <2,4> + 0.5 <3,4> + <3,5> + 12 <4,5>"
        @test to_cga_eoi_text(a) ==
            "3 <1,2> - <1,3> + 14 <1,o> - 3 <1,∞> - 0.75 <2,3> + 9 <2,o> - 4.5 <2,∞> + 0.5 <3,o> + 0.75 <3,∞> - 12 <o,∞>"
        @test to_ga_text(scalar_zero(s)) == "0"
        @test startswith(to_ga_latex(a), "3 ")
    end

    @testset "Julia functions" begin
        b = subspace(s, [0 1; 1 0; 0 0; 1 1; 0 2])
        p, q = bivector_from_subspace(s, a), random_bivector(s, MersenneTwister(1))
        f, g = similitude(s, [1.0, 2.0, 0.0, 0.0, 0.5]), exp(0.1 * q)
        @test a ∧ b ≈ outer_product(a, b)
        @test a ⋅ b == inner_product(a, b)
        @test ~a ≈ ga_reverse(a) && inv(a) ≈ ga_inverse(a) && -(-a) ≈ a && 2a / 2 ≈ a
        @test a[1] == basis_vector(a, 1) == first(a)
        @test Matrix(f * g) ≈ Matrix(f) * Matrix(g) && Matrix(f ∘ g) == Matrix(f * g)
        @test f(a) ≈ map_subspace(f, a) && f(p) isa Bivector && f(g) isa Similitude
        @test union(a, b) ≈ join(a, b) && symdiff(a, b) ≈ symmetric_difference(a, b)
        @test hash(a) == hash(subspace(s, a)) || a !== subspace(s, a)
        for x in (s, a, p, f, g, WittQuadraticSpace(2, 1), SylvesterQuadraticSpace([2.0 1.0; 1.0 3.0]))
            @test !isempty(sprint(show, x))
        end
    end

    @testset "Planes of a signal" begin
        e4 = EuclideanQuadraticSpace(4)
        b = random_bivector(e4, MersenneTwister(3))
        planes, rates = NuGA.Signals.invariant_planes(b)
        @test size(planes) == (2, 2, 4) && norm(rates) ≈ magnitude(b)
        L = generator_matrix(b)
        @test all(p -> L * planes[p, 1, :] ≈ -rates[p] * planes[p, 2, :], 1:2)
    end

    @testset "Types of the results" begin
        for t in (GrassmannSpace(4), EuclideanQuadraticSpace(4), euclidean(4), WittQuadraticSpace(3, 1), SylvesterQuadraticSpace(diagm([1.0, 2.0, 3.0, 4.0])))
            x = subspace(t, [1.0 0; 1 1; 0 1; 0 0])
            c = random_bivector(t, MersenneTwister(2))
            for y in (x, ~x, x ∧ [0, 0, 0, 1], hodge_dual(x), exp(c), c + c, exp(c)(x), project_subspace(x, x))
                @test typeof(base_space(y)) == typeof(t)
            end
        end
    end

    @testset "Conformal space of multivectors" begin
        A = NuGA.Algebra
        c = A.ConformalSpace(3)
        p, q, r = [1.0, 2.0, 3.0], [-1.0, 0.5, 2.0], [0.0, 1.0, -1.0]
        P, Q = A.point(c, p), A.point(c, q)
        @test A.distance_squared(c, P, 2 * Q) ≈ sum(abs2, p - q) && abs(A.sp(P, P)[]) < 1e-12
        s1 = -3 * A.sphere(c, p, 4.0)
        @test A.center(c, s1) ≈ p && A.squared_radius(c, s1) ≈ 4.0 && A.radius(c, s1) ≈ 2.0 && A.weight(c, s1) ≈ -3.0
        h = A.hyperplane(c, [0, 0, 2], 6)
        @test A.normal(c, h) ≈ [0, 0, 2] && A.distance_from_origin(c, h) ≈ 3.0 && abs(A.sp(P, h)[]) < 1e-12
        # The points lie on the round and the flat through them.
        circle, plane = A.round_through(c, p, q, r), A.flat_through(c, p, q, r)
        middle = A.point(c, (p + q + r) / 3)
        @test all(x -> A.enorm(A.point(c, x) ∧ circle) < 1e-9 * A.enorm(circle), (p, q, r))
        @test A.enorm(middle ∧ plane) < 1e-9 * A.enorm(plane) && A.enorm(middle ∧ circle) > 1e-3 * A.enorm(circle)
        @test A.to_opns(c, A.to_ipns(c, circle)) ≈ circle
        # The line through p and q from a point and a direction
        ga = euclidean(A.GeometricAlgebra)
        E = A.vector(ga, (q - p)...)
        @test A.flat(c, p, E) ≈ A.flat_through(c, p, q)
        @test A.direction(c, E) ≈ A.euclidean_blade(c, E) ∧ A.vector(c.algebra, 1, 1)
    end

    @testset "Other constructors and conversions" begin
        A, L = NuGA.Algebra, NuGA.LinAlg
        rng = MersenneTwister(6)
        @test signature(anti_euclidean(3)) == (0, 3, 0) && signature(lorentzian(4)) == (1, 3, 0) && signature(witt(3, 1, 1)) == (3, 1, 1)
        for t in (minkowski(4), WittQuadraticSpace(3, 1), SylvesterQuadraticSpace([2.0 1 0; 1 -1 0; 0 0 3]))
            n = dimensions(t)
            z = to_sylvester_space(t)
            @test metric_matrix(z) ≈ metric_matrix(t) && is_same_metric(z, t)
            C = coefficients_matrix(random_bivector(t, rng))
            @test map_bivector_from_canonical(t, map_bivector_to_canonical(t, C)) ≈ C
            ga = A.GeometricAlgebra(t)
            @test coefficients_matrix(A.to_bivector(A.bivector(ga, C), t)) ≈ C
            x, y = randn(rng, n), randn(rng, n)
            form = A.QuadraticForm(metric_matrix(t))
            @test inner_product(form, x, y) ≈ inner_product(t, x, y) && form == A.QuadraticForm(metric_matrix(t))
            B = randn(rng, n, 2)
            @test A.to_subspace(A.blade_from_columns(ga, B, 2.0), t) ≈ subspace(t, B, 2.0)
        end
        # Interpolation of plane rotations from any plane to any other, also with common directions
        for (u, v) in (([0, 0, 1, 0], [0, 0, 0, 1]), ([1, 0, 0, 0], [0, 0, 1, 0]), ([0, 1, 0, 0], [1, 0, 0, 0]), ([1, 0, 0, 0], [0, -1, 0, 0]))
            f, g = L.PlanarRotation([1, 0, 0, 0], [0, 1, 0, 0], 0.4), L.PlanarRotation(u, v, 1.2)
            @test Matrix(L.interpolate_to(f, g, 0.0)) ≈ Matrix(f) && Matrix(L.interpolate_to(f, g, 1.0)) ≈ Matrix(g)
            h = Matrix(L.interpolate_to(f, g, 0.5))
            @test h'h ≈ I && tr(h) ≈ 2 + 2cos(0.8)
        end
        @test to_ga_text(vector(euclidean(2), 1.5e-9, 2e-9)) == "1.5e-09 <1> + 2e-09 <2>"
        @test to_ga_latex(vector(euclidean(2), 0, 2e20)) isa String
    end

    @testset "Errors" begin
        null = vector(s, [1, 0, 0, 0, 1])
        @test_throws GeometryError inv(null)
        @test_throws GeometryError reflection(s, null)
        @test_throws GeometryError a + basis_subspace(s, 3, 5)
        @test_throws ArgumentError CanonicalQuadraticSpace([1, 2])
        @test_throws ArgumentError SylvesterQuadraticSpace([1 2; 3 4])
        @test_throws DimensionMismatch subspace(s, ones(3, 1))
        @test occursin("null", sprint(showerror, try inv(null) catch e; e end))
    end

    @testset "Validations report errors" begin
        t = test_spaces("euclidean", 3)[1]
        run(f; tolerance = 1e-10) = NuGA.Validations.run_check(Check(f, "check"; tolerance), "suite", t, 3, 1)
        @test passed(run((rng, t) -> 1e-12)) && passed(run((rng, t) -> (true, [0.0, 1e-11])))
        @test !passed(run((rng, t) -> 1e-9)) && !passed(run((rng, t) -> NaN)) && !passed(run((rng, t) -> (0.0, false)))
        r = run((rng, t) -> error("no result"))
        @test !passed(r) && occursin("no result", r.message) && occursin("FAIL", string(r)) && length(failures([r])) == 1
        x = DataStatistics([1.0, 2.0, 3.0, 2.0, 100.0])
        @test (minimum(x), median(x), maximum(x), outlier_ratio(x)) == (1.0, 2.0, 100.0, 0.2)
        @test_throws ArgumentError run_validations("no-such-suite")
    end
end
