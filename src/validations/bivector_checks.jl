# Checks of the bivectors.

coefficient_error(b::Bivector, c, scale::Real = 0.0) = relative_error(coefficients_matrix(b), c, scale)
commutator_reference(l1, l2) = l1 * l2 - l2 * l1

# B ∧ B in the exterior algebra
function wedge_square(c)
    n = size(c, 1)
    x = zeros(BigFloat, 1 << n)
    for i in 1:n, j in 1:n
        i < j && (x += c[i, j] * wedge_columns(eye(n)[:, [i, j]]))
    end
    y = zeros(BigFloat, 1 << n)
    for i in 1:n, j in 1:n
        i < j && (y += c[i, j] * wedge_vector(wedge_vector(x, eye(n)[:, i]), eye(n)[:, j]))
    end
    return y
end

"""The checks of the bivector suites, such as `"witt-bivector"`."""
const BIVECTOR_CHECKS = [
    Check("Generator and 2-form"; tolerance = 1e-14) do rng, t
        b = random_test_bivector(rng, t)
        c, m = big_array(coefficients_matrix(b)), t.metric
        size = norm(c) * map_size(m)
        (relative_error(generator_matrix(b), c * m, size), relative_error(get_2form_matrix(b), m * c * m, size * map_size(m)),
         coefficients_matrix(b) == -coefficients_matrix(b)')
    end,
    Check("Linear combinations and terms"; tolerance = 1e-14) do rng, t
        a, b = random_test_bivector(rng, t), random_test_bivector(rng, t)
        x, y = big_array(coefficients_matrix(a)), big_array(coefficients_matrix(b))
        terms = enumerate_indexed(a)
        (coefficient_error(2.0 * a - b / 3.0, 2x - y / 3), coefficient_error(-a, -x), all(p -> p[3] == x[p[1], p[2]], terms),
         length(terms) == binomial(dimensions(t), 2))
    end,
    Check("Inner product and distances"; tolerance = 1e-13) do rng, t
        a, b = random_test_bivector(rng, t), random_test_bivector(rng, t)
        x, y = big_array(coefficients_matrix(a)) * t.metric, big_array(coefficients_matrix(b)) * t.metric
        size = norm(x) * norm(y)
        (relative_error(inner_product(a, b), -tr(x * y) / 2, size), relative_error(norm_squared(a), -tr(x * x) / 2, norm(x)^2),
         relative_error(killing_form(a, b), (dimensions(t) - 2) * tr(x * y), dimensions(t) * size),
         relative_error(quad_blade_norm_squared(a), tr(x * x)^2 / 2 - tr(x^4), norm(x)^4),
         relative_error(euclidean_distance_to(a, b), norm(coefficients_matrix(a) - coefficients_matrix(b)) / sqrt(big(2))))
    end,
    Check("Determinant and Pfaffian"; tolerance = 1e-11) do rng, t
        b = random_test_bivector(rng, t)
        d = det(big_array(coefficients_matrix(b)))
        size = norm(coefficients_matrix(b))^dimensions(t)
        (relative_error(pfaffian_value(b)^2, isodd(dimensions(t)) ? 0.0 : d, size),
         relative_error(NuGA.value(determinant(b)), isodd(dimensions(t)) ? 0.0 : d, size))
    end,
    Check("Test for a single blade"; tolerance = 0.0) do rng, t
        a, b = random_test_bivector(rng, t), bivector_from_subspace(t.space, random_blade(rng, t, 2))
        x = big_array(coefficients_matrix(a))
        simple = norm(wedge_square(x)) <= 1e-9 * norm(x)^2
        is_simple_blade(a) == simple && is_simple_blade_deterministic(a) == simple && is_simple_blade(b) && is_simple_blade_deterministic(b)
    end,
    Check("Exponential"; tolerance = 1e-11) do rng, t
        b = random_test_bivector(rng, t, 3.0)
        e = reference_exp(big_array(coefficients_matrix(b)) * t.metric)
        f = exp(b)
        (relative_error(exp_as_matrix(b), e), relative_error(Matrix(f), e, norm(e)^2), is_rotation(f), length(f) <= dimensions(t))
    end,
    Check("Exponential applied to a vector"; tolerance = 1e-11) do rng, t
        b, v, s = random_test_bivector(rng, t), random_coordinates(rng, dimensions(t)), 2.0 * rand(rng)
        l = big_array(coefficients_matrix(b)) * t.metric
        x, size = reference_exp(s * l) * v, norm(v)
        (relative_error(apply_exponential(b, s, v), x, size), relative_error(apply_exponential_via_krylov(b, v, s, dimensions(t)), x, size),
         relative_error(apply_exponential_via_taylor(b, v), reference_exp(l) * v, size),
         !is_euclidean_space(t) || relative_error(apply_exponential_closed_form(b, s, v), x, size))
    end,
    Check("Cayley transform"; tolerance = 1e-11) do rng, t
        b = random_test_bivector(rng, t, 0.5)
        l = big_array(coefficients_matrix(b)) * t.metric
        x = (I + l) \ (I - l)
        relative_error(Matrix(get_cayley_transform_rotor(b)), x, norm(x)^2)
    end,
    Check("Commutator"; tolerance = 1e-13) do rng, t
        a, b = random_test_bivector(rng, t), random_test_bivector(rng, t)
        x, y = big_array(generator_matrix(a)), big_array(generator_matrix(b))
        size = norm(x) * norm(y)
        relative_error(generator_matrix(commutator(a, b)), commutator_reference(x, y), size)
    end,
    Check("Baker-Campbell-Hausdorff series"; tolerance = 1.0) do rng, t
        # The first omitted terms have the order 5.
        h = 0.02
        a, b = random_test_bivector(rng, t, h), random_test_bivector(rng, t, h)
        x, y, z = (big_array(generator_matrix(c)) for c in (a, b, bch_combinator(a, b)))
        size = max(norm(x), norm(y), h)
        Float64(norm(reference_exp(z) - reference_exp(x) * reference_exp(y)) / size^5)
    end,
    Check("Decomposition into blades"; tolerance = 1e-9) do rng, t
        b = random_test_bivector(rng, t)
        planes = [bivector_from_subspace(t.space, a) for a in decompose_to_blades(b)]
        ls = [big_array(generator_matrix(p)) for p in planes]
        c = sum(big_array(coefficients_matrix(p)) for p in planes; init = zeros(BigFloat, size(t.metric)))
        largest = maximum(norm, ls; init = big(norm(generator_matrix(b))))
        commutators = [Float64(norm(commutator_reference(x, y)) / largest^2) for x in ls for y in ls]
        # Commuting blades exist if every eigenvalue of the generator is real or imaginary, except in some degenerate metrics.
        l = eigvals(generator_matrix(b))
        splits = is_regular(t) && all(x -> min(abs(real(x)), abs(imag(x))) < 1e-9 * largest, l)
        (coefficient_error(b, c), splits ? maximum(commutators; init = 0.0) : 0.0)
    end,
    Check("Images under a linear map"; tolerance = 1e-12) do rng, t
        b, n = random_test_bivector(rng, t), dimensions(t)
        c, m, x = big_array(coefficients_matrix(b)), random_coordinates(rng, n, n), random_normal(rng, t)
        h = reference_reflection(t.metric, x)
        mirror = random_blade(rng, t, rand(rng, 1:regular_rank(t)); regular = true)
        r = 2 * reference_projection(t.metric, basis_matrix(mirror)) - I
        (coefficient_error(map_using(b, m), m * c * m', norm(m)^2 * norm(c)), coefficient_error(reflect_in_hyperplane(b, x), h * c * h', norm(h)^2 * norm(c)),
         coefficient_error(reflect_in_subspace(b, mirror), r * c * r', norm(r)^2 * norm(c) * 10))
    end,
    Check("Products with a vector"; tolerance = 1e-13) do rng, t
        b, v = random_test_bivector(rng, t), random_coordinates(rng, dimensions(t))
        x = big_array(generator_matrix(b)) * v
        (relative_error(apply_matrix(b, v), x, norm(v)), relative_error(left_contraction_with_vector(b, v), -x, norm(v)),
         relative_error(right_contraction_with_vector(b, v), x, norm(v)))
    end,
    Check("Projection on the support"; tolerance = 1e-9, when = is_regular) do rng, t
        a = random_blade(rng, t, 2; regular = true)
        b, v = bivector_from_subspace(t.space, a), random_coordinates(rng, dimensions(t))
        x = reference_projection(t.metric, basis_matrix(a)) * v
        y = big_array(generator_matrix(b)) * solve_support(b, apply_matrix(b, v))
        (relative_error(project_vector(b, v), x, norm(v)), relative_error(rejection_of_vector(b, v), v - x, norm(v)),
         relative_error(y, big_array(generator_matrix(b)) * v, norm(generator_matrix(b)) * norm(v)))
    end,
    Check("Interpolation"; tolerance = 1e-9, when = is_regular) do rng, t
        a, b = random_test_bivector(rng, t, 0.4), random_test_bivector(rng, t, 0.4)
        x, y, z = (exp_as_matrix(slerp(a, b, s)) for s in (0.0, 1.0, 0.5))
        half = big_array(z) * inv(big_array(exp_as_matrix(a)))
        # Two half steps give the full step.
        (relative_error(x, exp_as_matrix(a)), relative_error(y, exp_as_matrix(b)), relative_error(half * z, exp_as_matrix(b), norm(z)^2))
    end,
    Check("Normalization"; tolerance = 1e-12, when = is_definite_space) do rng, t
        relative_error(abs(norm_squared(normalize(random_test_bivector(rng, t)))), 1.0)
    end,
    Check("Errors for wrong arguments"; tolerance = 0.0) do rng, t
        b, n = random_test_bivector(rng, t), dimensions(t)
        all(raises, (() -> bivector(t.space, eye(n)), () -> bivector(t.space, zeros(n + 1, n + 1)), () -> apply_exponential(b, NaN, ones(n)),
                     () -> apply_matrix(b, ones(n + 1)), () -> inner_product(b, zero_bivector(euclidean(n + 1)))))
    end,
]
