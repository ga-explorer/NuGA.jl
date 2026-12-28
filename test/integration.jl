# Derivatives of derivatives, integrals, and alternating and differential forms.

using NuGA.Algebra, NuGA.Calculus, NuGA.Forms, NuGA.Outermorphisms
using NuGA.Outermorphisms: Outermorphism

near(a, b; atol = 1e-11) = (d = a - b; (d isa Multivector ? enorm(d) : norm(d)) <= atol * (1 + (b isa Multivector ? enorm(b) : norm(b))))
near(a::AlternatingForm, b; options...) = near(a.components, b; options...)
near(a::Multivector, b::AlternatingForm; options...) = near(a, b.components; options...)
near(a::AlternatingForm, b::AlternatingForm; options...) = a.degree == b.degree && near(a.components, b.components; options...)
random_vectors(ga, rng, n) = [random_vector(ga, rng) for _ in 1:n]

const E3 = euclidean(GeometricAlgebra, 3)
const MIXED = GeometricAlgebra(SylvesterQuadraticSpace([-1 0.3 0; 0.3 1 0.2; 0 0.2 2]))
const DEGENERATE = GeometricAlgebra(QuadraticForm([1 0 0; 0 1 0; 0 0 0]))
const e1, e2, e3 = vectors(E3, [1 0 0; 0 1 0; 0 0 1])
const NOTHING = scalar(E3, 0.0)
minkowski_algebra() = GeometricAlgebra(QuadraticForm([1 0; 0 -1]))

function random_form(ga, rng, k)
    a, v = [random_k_vector(ga, rng, k) for _ in 1:3], randn(rng, 3, 2)
    return DifferentialForm(ga, k, x -> (s = sum(v[i, 1] * x[i] for i in 1:3); t = sum(v[i, 2] * x[i] for i in 1:3); a[1] * (s * s) + a[2] * sin(t) + a[3]))
end
function random_map(ga, rng, m)
    c = random_vectors(ga, rng, m + 1)
    return (u...) -> foldl(+, (c[i] * (u[i] + 0.3 * sin(u[i] * u[mod1(i + 1, m)])) for i in 1:m); init = c[m+1])
end

@testset "Derivatives of derivatives" begin
    rng = MersenneTwister(1)
    for ga in (E3, MIXED)
        a, b, x = random_multivector(ga, rng), random_multivector(ga, rng), random_vector(ga, rng)
        f = y -> a * y * b * y * y + b * sin(scalar_part(y * y))
        φ = y -> scalar_part(y * y)^2
        @test near(curl(y -> curl(f, y), x), scalar(ga, 0.0); atol = 1e-10)
        @test near(divergence(y -> divergence(f, y), x), scalar(ga, 0.0); atol = 1e-10)
        @test near(vector_derivative(y -> vector_derivative(f, y), x), laplacian(f, x); atol = 1e-10)
        @test near(differential(y -> differential(f, y, a), x, b), mixed_differential(f, x, [a, b]); atol = 1e-10)
        @test near(differential(y -> higher_differential(f, y, a, 2), x, a), higher_differential(f, x, a, 3); atol = 1e-10)
        @test scalar_part(divergence(y -> gradient(φ, y), x)) ≈ laplacian(φ, x)
        @test near(vector_derivative(y -> vector_derivative(z -> laplacian(f, z), y), x), laplacian(y -> laplacian(f, y), x); atol = 1e-9)
        # The variables of the inner and the outer derivative stay apart.
        @test near(differential(y -> differential(z -> y * z * y, y, b), x, a), a * b * x + x * b * a; atol = 1e-10)
        @test near(differential(y -> differential(z -> z * z, x, y), x, a), a * x + x * a)
        @test near(differential(y -> y + differential(z -> z * z, a, b), x, a), a)
        @test_throws DivideError differential(_ -> div(1, 0), x, a)
        @test near(differential(z -> z * z, a, b), a * b + b * a)
    end
    @test_throws ArgumentError scalar_variable(1.0; order = 2) + scalar_from_rates(1.0, [1.0, 2.0])
end

@testset "Quadrature rules" begin
    for n in (1, 2, 5, 16, 101), p in 0:min(2n, 40)-1
        r = gauss_legendre_rule(n)
        @test sum(r.weights .* r.nodes[1, :] .^ p) ≈ 1 / (p + 1) rtol = 1e-13
    end
    r = simplex_rule(3, 4)
    @test all(sum(w * u[1]^p * u[2]^q * u[3]^s for (u, w) in zip(eachcol(r.nodes), r.weights)) ≈ factorial(p) * factorial(q) * factorial(s) / factorial(p + q + s + 3)
              for p in 0:5 for q in 0:5-p for s in 0:5-p-q)
    @test_throws ArgumentError gauss_legendre_rule(0)
end

@testset "Known sizes and moments" begin
    sphere = parametrized_domain((s, t) -> e1 + 2 * (sin(s) * cos(t) * e1 + sin(s) * sin(t) * e2 + cos(s) * e3), [(0, π), (0, 2π)]; periodic = [false, true])
    @test measure(sphere; order = 12) ≈ 16π
    @test near(directed_measure(sphere), NOTHING)
    solid = moments(cone(sphere, 5 * e3); signed = true, order = 12)
    @test solid.mass ≈ 32π / 3 && near(solid.centroid, e1) && solid.second_moment[2, 2] ≈ 32 * 4π / 15
    ring = curve_domain(t -> 3 * (cos(t) * e1 + sin(t) * e2), 0, 2π; periodic = true)
    @test boundary(ring) === nothing && near(directed_measure(cone(ring, NOTHING)), 9π * (e1 ∧ e2))
    brick = box_domain(e1, [2 * e1, 3 * e2, e1 + 4 * e3])
    @test measure(brick) ≈ 24 && length(boundary(brick)) == 6
    time = simplex_domain([vector(minkowski_algebra(), 0, 0), vector(minkowski_algebra(), 5, 3)])
    @test measure(time) ≈ 4 && integrate_adaptive(_ -> 1.0, time).value ≈ 4
    @test measure(polyline_domain([NOTHING, e1, e1 + e2]; closed = true)) ≈ 2 + sqrt(2)

    points = Float64[(i >> s) & 1 for s in (2, 1, 0), i in 0:7]
    quads = ([1, 2, 4, 3], [5, 7, 8, 6], [1, 5, 6, 2], [3, 4, 8, 7], [1, 3, 7, 5], [2, 6, 8, 4])
    cube = mesh_domain(E3, points, [q[k] for q in quads for k in ([1, 2, 3], [1, 3, 4])])
    @test measure(cube) ≈ 6 && boundary(cube) === nothing
    m = moments(cone(cube, vector(E3, 3, -1, 0.4)); signed = true)
    @test m.mass ≈ 1 && near(m.centroid, vector(E3, 0.5, 0.5, 0.5))
    space = EuclideanQuadraticSpace(3)
    @test Matrix(inertia_form(space, m)) ≈ I(3) / 6 && Matrix(inertia_form(space, m, NOTHING))[1, 2] ≈ -0.25
    open = mesh_domain(E3, points, [(1, 2, 3), (2, 4, 3), (3, 4, 5)])
    @test moments(open).second_moment ≈ moments(open, _ -> 1.0).second_moment
    @test length(boundary(open)) == 5 && boundary(boundary(open)) === nothing
    @test_throws ArgumentError mesh_domain(E3, points, [(1, 2, 2)])
    @test_throws ArgumentError moments(open; signed = true)

    # Gauss and Bonnet
    surface = manifold_from_parametrization((s, t) -> (1 + 0.2 * cos(s)) * sin(s) * (cos(t) * e1 + 1.5 * sin(t) * e2) + cos(s) * e3, 2)
    parameters = parametrized_domain((s, t) -> s * e1 + t * e2, [(0, π), (0, 2π)]; periodic = [false, true])
    total = integrate(parameters; order = [32, 8]) do u
        p = at(surface, u[1], u[2])
        sectional_curvature(p, tangent_vectors(p)...) * sqrt(det(gram_matrix(p)))
    end
    @test total ≈ 4π rtol = 1e-7
end

@testset "Adaptive integrals" begin
    line = curve_domain(t -> t * e1, -1, 2)
    peak = integrate_adaptive(x -> 1 / (1e-4 + x[1]^2), line)
    exact = 100 * (atan(200) + atan(100))
    @test peak.converged && abs(peak.value - exact) <= peak.error <= 1e-10 * exact
    root = integrate_adaptive(x -> sqrt(abs(x[1])), line; relative_tolerance = 1e-15, max_evaluations = 500)
    @test !root.converged && root.error > 0
    part = integrate_directed_adaptive((x, s) -> exp(-10 * x[1]) * s[1, 2], simplex_domain([NOTHING, e1, e2]))
    @test part.converged && part.value ≈ (9 + exp(-10)) / 100
    @test_throws ArgumentError integrate_adaptive(_ -> NaN, line)
end

@testset "Stokes' theorem, pullbacks and potentials" for ga in (E3, MIXED, DEGENERATE)
    rng = MersenneTwister(2)
    zero_form = scalar(ga, 0.0)
    plane = euclidean(GeometricAlgebra, 2)
    for k in 0:3
        w, z, x, center = random_form(ga, rng, k), random_form(ga, rng, 1), random_vector(ga, rng), random_vector(ga, rng)
        d = exterior_derivative(w)
        @test near(exterior_derivative(d)(x), zero_form)
        k == 3 && continue
        f, bounds = random_map(ga, rng, k + 1), fill((0, 1), k + 1)
        for domain in (parametrized_domain(f, bounds), parametrized_domain(f, bounds; simplex = true), simplex_domain(random_vectors(ga, rng, k + 2)))
            @test integrate(d, domain; order = 9) ≈ integrate(w, boundary(domain); order = 12) rtol = 1e-7
            @test integrate(d, -domain; order = 9) ≈ -integrate(d, domain; order = 9)
        end
        @test near(exterior_derivative(w ∧ z)(x), (d ∧ z + (-1)^k * (w ∧ exterior_derivative(z)))(x); atol = 1e-10)
        @test is_closed(d, [x]) && !is_closed(w, [x])
        @test near(exterior_derivative(potential(d, center))(x), d(x); atol = 1e-10)
        @test is_closed(w - potential(d, center), [x]; tolerance = 1e-9)
        g = random_map(ga, rng, 2)
        flat(y) = g(y[1], y[2])
        y = vector(plane, 0.4, 0.7)
        if k < 2
            @test near(exterior_derivative(pull_back(flat, plane, w))(y), pull_back(flat, plane, d)(y); atol = 1e-10)
        else
            square = box_domain(scalar(plane, 0.0), vectors(plane, [1 0; 0 1]))
            @test integrate(pull_back(flat, plane, w), square) ≈ integrate(w, parametrized_domain(g, [(0, 1), (0, 1)]))
        end
    end
end

@testset "Metric operations of forms" for ga in (E3, MIXED)
    rng = MersenneTwister(3)
    x, s = random_vector(ga, rng), sign(det(metric_matrix(ga)))
    for k in 0:3
        a, b = (AlternatingForm(random_k_vector(ga, rng, k), k) for _ in 1:2)
        @test near(a ∧ hodge_dual(b), volume_form(ga) * inner_product(a, b))
        @test near(form_from_multivector(to_multivector(a), k), a)
        @test near(hodge_dual(hodge_dual(a)), a * (s * (-1)^(k * (3 - k))))
        w = random_form(ga, rng, k)
        @test near(laplacian(w)(x), laplacian(y -> components_at(w, y), x); atol = 1e-10)
        @test near(form_of_field(ga, k, to_field(w))(x), w(x))
        k > 0 && @test near(codifferential(w)(x), hodge_dual(exterior_derivative(hodge_dual(w)))(x) * (s * (-1)^(3 * (k + 1) + 1)); atol = 1e-10)
    end
    c = random_multivector(ga, rng)
    field(y) = grade(y * c * y, 1)
    @test near(codifferential(form_of_field(ga, 1, field))(x), -divergence(field, x); atol = 1e-10)
    @test near(exterior_derivative(flux_form(ga, field))(x), volume_form(ga) * scalar_part(divergence(field, x)); atol = 1e-10)
end

@testset "Alternating forms" begin
    rng, ga = MersenneTwister(4), DEGENERATE
    u, v = random_vectors(ga, rng, 2)
    w, a, b = AlternatingForm(random_k_vector(ga, rng, 2)), linear_form(ga, [1, 2, 3]), linear_form(ga, [-1, 0.5, 2])
    @test (a ∧ b)(u, v) ≈ a(u) * b(v) - a(v) * b(u)
    @test w(u, v) ≈ -w(v, u) ≈ interior_product(u, w)(v) ≈ w(u ∧ v) ≈ sum(w[i, j] * u[i] * v[j] for i in 1:3, j in 1:3)
    m, p, q = randn(rng, 3, 2), randn(rng, 2), randn(rng, 2)
    @test pull_back(m, EuclideanQuadraticSpace(2), w)(p, q) ≈ w(m * p, m * q)
    @test pull_back(Outermorphism(EuclideanQuadraticSpace(2), EuclideanQuadraticSpace(3), m), w)(p, q) ≈ w(m * p, m * q)
    @test AlternatingForm(ga, 2, [(3, 1) => 2.0]) ≈ 2 * coordinate_form(ga, 3, 1)
    @test_throws ArgumentError to_multivector(a)
    @test_throws ArgumentError hodge_dual(a)
    @test_throws ArgumentError a(u, v)
    space = EuclideanQuadraticSpace(3)
    form = BilinearForm(space, randn(rng, 3, 3))
    @test Matrix(BilinearForm(space, AlternatingForm(form))) ≈ Matrix(skew_part(form))
end

@testset "Work, flux and electrodynamics" begin
    sphere = parametrized_domain((s, t) -> 2 * (sin(s) * cos(t) * e1 + sin(s) * sin(t) * e2 + cos(s) * e3), [(0, π), (0, 2π)]; periodic = [false, true])
    @test integrate(flux_form(E3, identity), sphere; order = 12) ≈ 32π
    path = curve_domain(t -> (1 + t) * (cos(t) * e1 + sin(t) * e2) + t * t * e3, 0, 3)
    work, stop = form_of_field(E3, 1, x -> x * -(scalar_part(x * x)^-1.5)), 1 / sqrt(16 + 81)
    @test integrate(work, path; order = 40) ≈ stop - 1 ≈ integrate_adaptive(work, path).value
    @test scalar_part(potential(work, e1; order = 40)(e1 + e2).components) ≈ 1 / sqrt(2) - 1
    @test integrate(DifferentialForm(E3, 0, x -> x[3]), boundary(path)) ≈ 9
    # A plane wave: dF = 0 is Faraday's law, and δF = 0 the law without sources.
    ga = GeometricAlgebra(QuadraticForm([-1 0 0 0; 0 1 0 0; 0 0 1 0; 0 0 0 1]))
    f = exterior_derivative(DifferentialForm(ga, 1, [2 => x -> sin(2 * (x[4] - x[1])), 3 => x -> cos(2 * (x[4] - x[1]))]))
    p = vector(ga, 0.3, 1, -2, 0.7)
    @test is_closed(f, [p]) && enorm(f(p).components) > 1 && enorm(codifferential(f)(p).components) < 1e-13
    tube = box_domain(p, vectors(ga, [1 0 0; 0.2 1 0; 0 0 1; 0.1 1 0.5]))
    @test abs(integrate(f, boundary(tube); order = 10)) < 1e-12
    @test_throws ArgumentError integrate(f, tube)
end
