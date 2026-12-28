# Bilinear forms in regular and degenerate metrics.

using NuGA.Forms, NuGA.Outermorphisms

near(a, b, tolerance = 1e-10) = norm(a - b) <= tolerance * max(norm(a), norm(b), 1e-300)
positive(rng, n) = (a = randn(rng, n, n); a * a' + 0.1I)

@testset "Values, parts and maps in $(nameof(typeof(space)))" for space in (EuclideanQuadraticSpace(4), galilean(4), WittQuadraticSpace(3, 1))
    rng = MersenneTwister(1)
    a, b = BilinearForm(space, randn(rng, 4, 4)), BilinearForm(space, randn(rng, 4, 4))
    x, y = randn(rng, 4), randn(rng, 4)
    @test a(x, y) ≈ x' * Matrix(a) * y
    @test transpose(a)(x, y) ≈ a(y, x)
    @test evaluate_quadratic(a, x) ≈ symmetric_part(a)(x, x)
    @test (2a - b / 4 + -a)(x, y) ≈ a(x, y) - b(x, y) / 4
    @test near(Matrix(symmetric_part(a) + skew_part(a)), Matrix(a))
    @test is_symmetric(symmetric_part(a)) && is_skew(skew_part(a)) && !is_symmetric(a) && !is_skew(a)
    @test BilinearForm(space)(x, y) ≈ inner_product(space, x, y)

    small = EuclideanQuadraticSpace(3)
    f = Outermorphism(small, space, randn(rng, 4, 3))
    u, v = subspace(small, randn(rng, 3, 2), 1.5), subspace(small, randn(rng, 3, 2))
    @test pull_back(f, a)(x[1:3], y[1:3]) ≈ a(f(x[1:3]), f(y[1:3]))
    @test evaluate_blades(pull_back(f, a), u, v) ≈ evaluate_blades(a, f(u), f(v))
    @test evaluate_blades(BilinearForm(small), u, u) ≈ magnitude(u)^2
    @test evaluate_blades(a, f(u), subspace(space, x)) == 0
    c = orthogonal_complement(a, f(u))
    @test grade(c) == 2 && norm(evaluate_many(a, basis_matrix(f(u)), basis_matrix(c))) < 1e-12
    if is_degenerate(space)
        @test_throws ArgumentError to_operator(a)
    else
        @test inner_product(space, x, to_operator(a)(y)) ≈ a(x, y)
        @test near(Matrix(BilinearForm(to_operator(a))), Matrix(a))
        @test near(Matrix(from_bivector(BilinearForm, to_bivector(a))), Matrix(skew_part(a)))
    end
    @test inner_product(to_quadratic_space(a), x, y) ≈ symmetric_part(a)(x, y)
    @test_throws ArgumentError BilinearForm(space, randn(rng, 3, 4))
end

@testset "Rank, signature and radical with units of the size $scale" for scale in (1.0, 1e6)
    rng, space, units = MersenneTwister(2), EuclideanQuadraticSpace(5), Diagonal([1.0, scale, 1 / scale, 1.0, scale])
    p = randn(rng, 5, 5)
    s = BilinearForm(space, units * p * Diagonal([2, 1, -3, 0, 0]) * p' * units)
    @test signature(s) == (2, 1, 2) && rank(s) == 3 && is_degenerate(s) && is_indefinite(s)
    n = radical(s)
    @test grade(n) == 2 && norm(units * Matrix(s) * basis_matrix(n)) < 1e-8 * norm(units * Matrix(s))
    k = skew_part(BilinearForm(space, randn(rng, 5, 5)))
    @test rank(k) == 4 && grade(radical(k)) == 1
    d = BilinearForm(space, units * positive(rng, 5) * units)
    @test is_positive_definite(d) && is_positive_semidefinite(d) && !is_positive_semidefinite(-d) && grade(radical(d)) == 0
    @test signature(BilinearForm(space, zeros(5, 5))) == (0, 0, 5)
end

@testset "Principal axes, modes and the nearest positive form" begin
    rng = MersenneTwister(3)
    space = SylvesterQuadraticSpace(positive(rng, 4))
    k, m = BilinearForm(space, positive(rng, 4)), BilinearForm(space, positive(rng, 4))
    for second in (nothing, m)
        axes = principal_axes(k, second)
        v, n = axes.vectors, second === nothing ? get_metric_matrix(space) : Matrix(m)
        @test near(v' * n * v, I(4)) && near(v' * Matrix(k) * v, Diagonal(axes.values)) && issorted(axes.values)
        @test near(Matrix(form_with_values(axes)), Matrix(k))
    end
    @test near(principal_axes(k, m).values, eigvals(Symmetric(Matrix(k)), Symmetric(Matrix(m))))
    @test_throws ArgumentError principal_axes(BilinearForm(space, randn(rng, 4, 4)))
    @test_throws ArgumentError principal_axes(k, -m)
    @test_throws ArgumentError principal_axes(BilinearForm(minkowski(4)))

    form = BilinearForm(space, randn(rng, 4, 4))
    root = inv(cholesky(Symmetric(get_metric_matrix(space))).L)
    gap(b) = norm(root * (Matrix(b) - Matrix(form)) * root')
    best = nearest_positive(form)
    @test is_positive_semidefinite(best)
    @test all(1:100) do _
        a = 0.3rand(rng) * randn(rng, 4, 4)
        gap(nearest_positive(BilinearForm(space, Matrix(best) + a + a'))) >= gap(best) - 1e-12
    end
    @test principal_axes(nearest_positive(form, 0.5)).values[1] ≈ 0.5
    @test near(Matrix(nearest_positive(k)), Matrix(k))
end
