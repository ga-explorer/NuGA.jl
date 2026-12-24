# Repeated eigenvalues, nilpotent parts, negative definite and degenerate metrics, and other cases that random input does not reach.

using NuGA.Geometry

wedge(s, i, j) = bivector_from_outer_product(s, eye(dimensions(s))[:, i], eye(dimensions(s))[:, j])
eye(n) = Matrix{Float64}(I, n, n)

"True if the blades add up to the bivector and their generators commute."
function is_commuting_decomposition(b, blades)
    parts = [bivector_from_subspace(base_space(b), x) for x in blades]
    ls = generator_matrix.(parts)
    return isapprox(reduce(+, parts), b; atol = 1e-9) && all(norm(x * y - y * x) < 1e-9 for x in ls, y in ls)
end

@testset "Special cases" begin
    @testset "Planes of bivectors" begin
        s = from_signature(4, 1)
        r = Matrix(random_similitude(s, MersenneTwister(1), 4))
        for b in (wedge(s, 1, 2) + wedge(s, 3, 4),                                   # a repeated rate
                  wedge(s, 1, 2) + 2 * wedge(s, 3, 5),                               # a rotation and a boost
                  wedge(s, 1, 2) + wedge(s, 3, 4) + wedge(s, 3, 5))                  # a rotation and a null rotation
            @test is_commuting_decomposition(b, decompose_to_blades(b))
            c = map_using(b, r)
            @test is_commuting_decomposition(c, decompose_to_blades(c))
        end
        s = from_signature(4, 0, 2)                                                  # with translations along two null directions
        for b in (wedge(s, 1, 5) + wedge(s, 2, 6), wedge(s, 1, 2) + wedge(s, 3, 5) + 2 * wedge(s, 4, 6), wedge(s, 1, 5) + wedge(s, 5, 6))
            @test is_commuting_decomposition(b, decompose_to_blades(b))
            @test exp_as_matrix(b) ≈ exp(generator_matrix(b))
        end
        # Complex eigenvalues: no commuting planes exist, but the sum is right and a warning is logged.
        s = from_signature(2, 2)
        b = wedge(s, 1, 2) + wedge(s, 3, 4) * 0.5 + wedge(s, 1, 3) + 0.7 * wedge(s, 2, 4)
        if any(z -> abs(real(z)) > 1e-6 && abs(imag(z)) > 1e-6, eigvals(generator_matrix(b)))
            blades = @test_logs (:warn,) decompose_to_blades(b)
            @test reduce(+, [bivector_from_subspace(s, x) for x in blades]) ≈ b
        end
        e4 = EuclideanQuadraticSpace(4)
        f = exp(wedge(e4, 1, 2) + wedge(e4, 3, 4))                                   # equal angles in two planes
        planes = get_invariant_bivector_subspaces(f)
        @test length(planes) == 2 && all(p -> is_invariant_subspace(f, p), planes)
    end

    @testset "Logarithms" begin
        s = from_signature(2, 2)
        boost(φ, i, j) = φ * wedge(s, i, j)
        minus_boosts(φ, ψ) = -exp_as_matrix(boost(φ, 1, 3) + boost(ψ, 2, 4))
        @test is_isometry_in_exp_image(s, minus_boosts(0.5, 0.5))
        @test !is_isometry_in_exp_image(s, minus_boosts(0.5, 0.9))                   # single negative eigenvalues
        @test is_isometry_in_exp_image(minkowski(4), diagm([-1.0, -1, 1, 1]))
        e3 = EuclideanQuadraticSpace(3)
        half_turn = similitude_from_isometry_matrix(e3, diagm([-1.0, -1, 1]))
        @test exp(log(half_turn)) ≈ half_turn && get_primary_rotation_angle(half_turn) ≈ π
        shear = exp(wedge(galilean(3), 1, 3) * 2.0)
        @test exp(log(shear)) ≈ shear
    end

    @testset "Optimal frames" begin
        rng = MersenneTwister(2)
        a, b = randn(rng, 3, 3), randn(rng, 3, 3)
        e3, negative = EuclideanQuadraticSpace(3), anti_euclidean(3)
        for m in (b, -b)                                                             # one of them needs a reflection
            r = get_optimal_frame_rotation_matrix(negative, a, m)
            @test r'r ≈ I && det(r) ≈ 1
        end
        for s in (minkowski(4), WittQuadraticSpace(3, 1), galilean(4), from_signature(2, 1, 1)), k in 1:3
            f = Matrix(random_similitude(s, rng, 2))
            x = randn(rng, 4, k)
            g = get_optimal_frame_isometry_matrix(s, x, f * x)
            @test is_isometry(s, g) && g * x ≈ f * x
        end
        # Frames in the radical only: any isometry of the product keeps them.
        s = from_signature(2, 0, 2)
        x = [0.0 0; 0 0; 1 0; 0 1]
        @test get_optimal_frame_isometry_matrix(s, x, x) * x ≈ x
    end

    @testset "Eigenspaces" begin
        e4 = EuclideanQuadraticSpace(4)
        q = Matrix(random_similitude(e4, MersenneTwister(3), 4))
        dims(pairs) = sort([(round(real(λ); digits = 6), round(imag(λ); digits = 6), grade(x)) for (λ, x) in pairs])
        symmetric = q * diagm([2.0, 2.0, -1.0, 5.0]) * q'
        @test dims(get_standard_eigenspaces(e4, symmetric)) == dims(get_generalized_eigenspaces(e4, symmetric)) ==
              [(-1.0, 0.0, 1), (2.0, 0.0, 2), (5.0, 0.0, 1)]
        jordan = q * [3.0 1 0 0; 0 3 1 0; 0 0 3 0; 0 0 0 1] * q'
        @test dims(get_generalized_eigenspaces(e4, jordan)) == [(1.0, 0.0, 1), (3.0, 0.0, 3)]
        rotation_block = [cos(1) -sin(1); sin(1) cos(1)]
        defective_pair = q * [rotation_block eye(2); zeros(2, 2) rotation_block] * q'
        @test [grade(x) for (_, x) in get_generalized_eigenspaces(e4, defective_pair)] == [4]
        @test [grade(x) for (_, x) in get_standard_eigenspaces(e4, defective_pair)] == [2]
        @test dims(get_generalized_eigenspaces(e4, zeros(4, 4))) == [(0.0, 0.0, 4)]
        for p in (symmetric, jordan, defective_pair), (_, x) in get_generalized_eigenspaces(e4, p)
            @test map_using(x, p) ⊆ x || is_near_zero(map_using(x, p))
        end
    end

    @testset "Conformal elements" begin
        cga = CanonicalCGaGeometricSpace(3)
        sphere = decode_ipns_blade(cga, ipns_hyper_sphere(cga, [1, 2, 3], 4))
        points = get_supporting_points(sphere, 12)
        @test length(points) == 12 && all(p -> norm(p - [1, 2, 3]) ≈ 2, points) && rank(reduce(hcat, points) .- [1, 2, 3]) == 3
        circle = opns_real_round(cga, [[1, 0, 0], [0, 1, 0], [-1, 0, 0]])
        @test all(p -> opns_round_contains_point(cga, circle, p), get_supporting_points(decode_opns_blade(cga, circle), 7))
        # The reflection of a point on a circle's axis in the circle returns after two applications.
        disk = basis_subspace(euclidean_space_base(cga), 1, 2)
        f = circle_reflection(cga, [0, 0, 0], 1.0, disk, 0.0)
        @test f * f ≈ identity_similitude(base_space(circle))
        g = circular_rotation(cga, [0, 0, 0], 1.0, [0, 0, 1], 0.7)
        @test is_same_span(g(circle), circle) && !is_same_span(g(point(cga, [2, 0, 0])), point(cga, [2, 0, 0]))
        # x -> x / |x|² moves infinity to the origin, so a transversion is a translation between two inversions.
        t = transversion(cga, [0.1, 0.2, 0])
        i = spherical_inversion(cga, zeros(3), 1)
        x = decode_ipns_round_center(cga, (i * t * i)(point(cga, [1, 1, 1]))) - [1, 1, 1]
        y = decode_ipns_round_center(cga, (i * t * i)(point(cga, [3, -1, 0]))) - [3, -1, 0]
        @test x ≈ y && norm(cross(x, [0.1, 0.2, 0])) < 1e-9
    end

    @testset "Small spaces" begin
        for s in (euclidean(1), anti_euclidean(1), galilean(2), WittQuadraticSpace(1, 1), SylvesterQuadraticSpace(fill(-3.0, 1, 1)))
            n = dimensions(s)
            @test exp(zero_bivector(s)) ≈ identity_similitude(s)
            @test Matrix(similitude_from_isometry_matrix(s, eye(n))) ≈ I
            @test grade(pseudoscalar(s)) == n && grade(hodge_dual(pseudoscalar(s))) == 0 && grade(hodge_dual(scalar(s))) == n
            @test join(scalar(s), scalar(s)) ≈ scalar(s)
            @test isempty(decompose_to_blades(zero_bivector(s)))
        end
    end
end
