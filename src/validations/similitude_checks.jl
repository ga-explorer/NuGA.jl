# Checks of the similitudes.

random_test_similitude(rng, t, k = rand(rng, 1:dimensions(t)), s = 0.3 + 2.0 * rand(rng)) = similitude(t.space, random_normals(rng, t, k), s)
reference_matrix(t, f::Similitude) = scaling_factor(f) * reference_isometry(t.metric, reflection_vectors_matrix(f))
matrix_size(x) = max(1.0, Float64(norm(x)))

"""The checks of the similitude suites, such as `"witt-similitude"`."""
const SIMILITUDE_CHECKS = [
    Check("Matrix of the map"; tolerance = 1e-12) do rng, t
        f = random_test_similitude(rng, t)
        a = reference_matrix(t, f)
        (relative_error(Matrix(f), a, matrix_size(a)^2), relative_error(get_isometry_matrix(f), a / scaling_factor(f), matrix_size(a)^2),
         isometry_error(t.metric, get_isometry_matrix(f)))
    end,
    Check("Images of vectors, blades and bivectors"; tolerance = 1e-11) do rng, t
        f = random_test_similitude(rng, t)
        a, n = reference_matrix(t, f), dimensions(t)
        x, b, c = random_coordinates(rng, n, 3), random_blade(rng, t, rand(rng, 0:n)), random_test_bivector(rng, t)
        size = matrix_size(a)
        (relative_error(f(x[:, 1]), a * x[:, 1], size), relative_error(f(x), a * x, size),
         blade_error(f(b), wedge_columns(a * big_array(basis_matrix(b)), weight(b)), size^grade(b)),
         coefficient_error(f(c), a * big_array(coefficients_matrix(c)) * a', size^2 * norm(coefficients_matrix(c))))
    end,
    Check("Composition, inverse and conjugation"; tolerance = 1e-10) do rng, t
        f, g = random_test_similitude(rng, t, 2), random_test_similitude(rng, t, 3)
        a, b = reference_matrix(t, f), reference_matrix(t, g)
        size = matrix_size(a)^2 * matrix_size(b)^2 * matrix_size(inv(a))
        (relative_error(Matrix(f * g), a * b, size), relative_error(Matrix(inv(f)), inv(a), size), relative_error(Matrix(f / g), a / b, size * matrix_size(inv(b))),
         relative_error(Matrix(f(g)), a * b / a, size), Matrix((f * g) * f) == Matrix(f * (g * f)))
    end,
    Check("Inner products are scaled"; tolerance = 1e-10) do rng, t
        f, n = random_test_similitude(rng, t), dimensions(t)
        u, v = random_coordinates(rng, n), random_coordinates(rng, n)
        relative_error(inner_product(t.space, f(u), f(v)), scaling_factor(f)^2 * dot(big_array(u), t.metric * v), metric_size(t) * matrix_size(Matrix(f))^2)
    end,
    Check("Parity and identity component"; tolerance = 0.0) do rng, t
        f = random_test_similitude(rng, t)
        squares = [dot(big_array(x), t.metric * x) for x in eachcol(reflection_vectors_matrix(f))]
        even, spatial = iseven(length(f)), iseven(count(<(0), squares))
        reflection_count(f) == length(squares) && is_proper_rotation(f) == even && count_negative_norm_reflections(f) == count(<(0), squares) &&
            is_in_identity_component(f) == (even && spatial) && is_scaled_rotation(f) == (even && spatial) && !is_rotation(with_scaling_factor(f, 2.0))
    end,
    Check("Smallest number of reflections"; tolerance = 1e-11, when = is_regular) do rng, t
        k, n = rand(rng, 0:n_reflections(t)), dimensions(t)
        a = reference_isometry(t.metric, random_normals(rng, t, k))
        f = similitude_from_isometry_matrix(t.space, Float64.(a))
        # rank(A − I) reflections for k ≤ n (Scherk), otherwise n or n − 1 with the same parity
        (length(f) == (k <= n ? k : iseven(k - n) ? n : n - 1), relative_error(Matrix(f), a, matrix_size(a)^2))
    end,
    Check("Normalized reflections"; tolerance = 1e-11) do rng, t
        f = random_test_similitude(rng, t)
        g = normalize_reflections(f)
        squares = [abs(dot(big_array(x), t.metric * x)) for x in eachcol(reflection_vectors_matrix(g))]
        (relative_error(squares, ones(length(f))), relative_error(Matrix(g), Matrix(f), matrix_size(Matrix(f))^2))
    end,
    Check("Logarithm"; tolerance = 1e-9) do rng, t
        b = random_test_bivector(rng, t, 1.5)
        f = with_scaling_factor(exp(b), 2.0)
        l = log(f)
        (has_bivector_logarithm(f), relative_error(reference_exp(big_array(coefficients_matrix(l)) * t.metric), exp_as_matrix(b)),
         relative_error(generator_matrix(l), generator_matrix(b)), relative_error(get_logarithm_matrix(f), generator_matrix(b)))
    end,
    Check("Similitude of a bivector"; tolerance = 1e-11) do rng, t
        b, a = random_test_bivector(rng, t, 2.0), random_blade(rng, t, 2) * (1.0 / max(1.0, metric_size(t)))
        l = big_array(generator_matrix(b))
        e, d = reference_exp(l), reference_exp(big_array(get_bivector_matrix(a)) * t.metric)
        (relative_error(Matrix(similitude_from_bivector(t.space, b, 1.5)), 1.5 * e, matrix_size(e)^2),
         relative_error(Matrix(similitude_from_bivector_coefficients_matrix(t.space, coefficients_matrix(b))), e, matrix_size(e)^2),
         relative_error(Matrix(similitude_from_bivector_isometry_generator_matrix(t.space, generator_matrix(b))), e, matrix_size(e)^2),
         relative_error(Matrix(similitude_from_bivector(t.space, a, 1.5)), 1.5 * d, matrix_size(d)^2))
    end,
    Check("Rotation in a plane"; tolerance = 1e-11) do rng, t
        a, angle = random_blade(rng, t, 2), 3.0 * rand(rng) / max(1.0, metric_size(t))
        u, v = eachcol(big_array(basis_matrix(a)))
        e = reference_exp(-big(angle) * (u * v' - v * u') * t.metric)
        p, r = rotation(t.space, a, angle), rotation(t.space, a, 0.5 * angle)
        (relative_error(Matrix(p), e, matrix_size(e)^2), relative_error(Matrix(composite_rotation(t.space, (a, 0.5 * angle), (a, 0.5 * angle))), e, matrix_size(e)^3),
         relative_error(Matrix(r * r), e, matrix_size(e)^3))
    end,
    Check("Reflection in a subspace"; tolerance = 1e-10) do rng, t
        k = rand(rng, 1:regular_rank(t))
        a, b = random_blade(rng, t, k; regular = true), random_blade(rng, t, k; regular = true)
        x, y = (2 * reference_projection(t.metric, basis_matrix(c)) - I for c in (a, b))
        # In a degenerate metric this map is an isometry, but the radical is reversed, which reflections cannot do.
        is_regular(t) || return true
        size = matrix_size(x)^2 * matrix_size(y)^2
        (relative_error(Matrix(reflection(t.space, a)), x, size), relative_error(Matrix(composite_reflection(t.space, a, b)), y * x, size))
    end,
    Check("Reflections of the map"; tolerance = 1e-10) do rng, t
        f, x = random_test_similitude(rng, t, 2), random_normal(rng, t)
        h, a = reference_reflection(t.metric, x), reference_matrix(t, f)
        planes = get_reflection_hyperplanes(f)
        orthogonality = [Float64(norm(big_array(basis_matrix(p))' * t.metric * get_reflection_vector(f, i))) / (metric_size(t) * norm(get_reflection_vector(f, i)))
                         for (i, p) in enumerate(planes) if is_regular(t)]
        (relative_error(Matrix(reflect_in_hyperplane(f, x)), h * a * h, matrix_size(h)^2 * matrix_size(a)^2), maximum(orthogonality; init = 0.0))
    end,
    Check("Eigenvectors and invariant subspaces"; tolerance = 1e-7, when = is_definite_space) do rng, t
        f = random_test_similitude(rng, t)
        r = get_isometry_matrix(f)
        spaces = get_standard_eigenspaces(f)
        vectors = get_eigenvectors(f)
        (sum(p -> grade(p[2]), spaces) == dimensions(t), length(vectors) == dimensions(t),
         maximum(norm(r * v - l * v) for (l, v) in vectors), maximum(span_error(basis_matrix(a), r * basis_matrix(a)) for (_, a) in spaces),
         all(a -> is_invariant_subspace(f, a), get_invariant_vector_subspaces(f)), all(a -> is_invariant_subspace(f, a), get_invariant_bivector_subspaces(f)))
    end,
    Check("Largest rotation angle"; tolerance = 1e-9, when = is_euclidean_space) do rng, t
        q, angle = random_orthogonal(rng, dimensions(t)), rand(rng, (1e-6, 1e-2, 1.0)) * 3.1 * rand(rng)
        f = rotation(t.space, subspace(t.space, q[:, 1:2]), angle)
        relative_error(get_primary_rotation_angle(f), angle, 1e-6)
    end,
    Check("Errors for wrong arguments"; tolerance = 0.0) do rng, t
        f, n = random_test_similitude(rng, t, 1), dimensions(t)
        all(raises, (() -> similitude(t.space, zeros(n, 1)), () -> f(ones(n + 1)), () -> inv(with_scaling_factor(f, 0.0)), () -> log(f), () -> f * identity_similitude(euclidean(n + 1)),
                     () -> similitude(t.space, ones(n + 1, 1)), () -> with_scaling_factor(f, NaN)))
    end,
]
n_reflections(t::TestSpace) = dimensions(t) + 3
