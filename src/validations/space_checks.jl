# Checks of the spaces: metric, frames, isometries, factories.

"""True if the function raises one of the documented errors."""
function raises(f)
    try
        f()
        return false
    catch e
        return e isa Union{ArgumentError,DimensionMismatch,GeometryError,BoundsError}
    end
end

random_isometry(rng, t, k = rand(rng, 1:dimensions(t))) = Float64.(reference_isometry(t.metric, random_normals(rng, t, k)))
map_size(a) = Float64(norm(a))

"""The checks of the space suites, such as `"witt-space"`."""
const SPACE_CHECKS = [
    Check("Metric matrix"; tolerance = 1e-14) do rng, t
        relative_error(metric_matrix(t.space), t.metric)
    end,
    Check("Accessors of the metric matrix"; tolerance = 0.0) do rng, t
        m = metric_matrix(t.space)
        get_metric_matrix(t.space) == m && get_metric_matrix(t.space) !== m && get_metric_matrix_diagonal(t.space) == diag(m) &&
            get_metric_matrix_inverse(t.space) == metric_matrix_inverse(t.space) && issymmetric(m)
    end,
    Check("Inverse of the metric matrix (Penrose conditions)"; tolerance = 1e-12) do rng, t
        x, m = big_array(metric_matrix_inverse(t.space)), t.metric
        (relative_error(m * x * m, m), relative_error(x * m * x, x), relative_error(m * x, (m * x)'))
    end,
    Check("Determinant of the metric"; tolerance = 1e-12) do rng, t
        d = NuGA.value(metric_matrix_determinant(t.space))
        is_regular(t) ? relative_error(d, det(t.metric)) : d == 0.0
    end,
    Check("Weight of the inverse pseudoscalar"; tolerance = 1e-12) do rng, t
        w = inverse_pseudoscalar_weight(t.space)
        is_regular(t) ? relative_error(w, reverse_sign(dimensions(t)) / det(t.metric)) : isinf(w)
    end,
    Check("Signature and predicates"; tolerance = 0.0) do rng, t
        s = t.space
        p, q, r = (count(==(x), t.eta) for x in (1.0, -1.0, 0.0))
        signature(s) == (p, q, r) && dimensions(s) == p + q + r && metric_rank(s) == p + q && is_degenerate(s) == (r > 0) &&
            is_positive_definite(s) == (q + r == 0) && is_negative_definite(s) == (p + r == 0) && is_pseudo_euclidean(s) == (r == 0) &&
            is_euclidean(s) == (max_abs(Float64.(t.metric) - I) < 1e-12) && is_non_euclidean(s) != is_euclidean(s) &&
            has_minkowski_signature(s) == (q == 1 && r == 0 && p >= 1) && has_galilean_signature(s) == (q == 0 && r == 1 && p >= 1) &&
            is_valid(s) && is_valid(tolerances(s)) && is_non_diagonal(s) != is_diagonal(s)
    end,
    Check("Products of a vector and the metric"; tolerance = 1e-14) do rng, t
        x = random_coordinates(rng, dimensions(t), 3)
        size = map_size(t.metric) * norm(x)
        (relative_error(get_metric_weighted_column_vectors(t.space, x), t.metric * x, size),
         relative_error(get_metric_weighted_vector(t.space, x[:, 1]), t.metric * x[:, 1], size))
    end,
    Check("Inner product, norm and distance"; tolerance = 1e-14) do rng, t
        u, v = random_coordinates(rng, dimensions(t)), random_coordinates(rng, dimensions(t))
        ip(a, b) = dot(big_array(a), t.metric * big_array(b))
        size, d = map_size(t.metric) * dimensions(t), big_array(u) - big_array(v)
        (relative_error(inner_product(t.space, u, v), ip(u, v), size), relative_error(norm_squared(t.space, u), ip(u, u), size),
         relative_error(distance_squared(t.space, u, v), ip(d, d), size),
         relative_error(norm(t.space, u)^2, abs(ip(u, u)), size), relative_error(distance(t.space, u, v)^2, abs(ip(d, d)), size))
    end,
    Check("Null vectors"; tolerance = 0.0) do rng, t
        i, j, k = (findfirst(==(x), t.eta) for x in (1.0, -1.0, 0.0))
        f = t.frame
        !is_null_vector(t.space, random_normal(rng, t)) && (k === nothing || is_null_vector(t.space, f[:, k])) &&
            (i === nothing || j === nothing || (is_null_vector(t.space, 3.0 * (f[:, i] + f[:, j])) && !is_null_vector(t.space, f[:, i] + 1.01 * f[:, j])))
    end,
    Check("Gram matrix"; tolerance = 1e-14) do rng, t
        b = random_coordinates(rng, dimensions(t), 3)
        relative_error(get_metric_gram_matrix(t.space, b), big_array(b)' * t.metric * b, map_size(t.metric) * norm(b)^2)
    end,
    Check("Pseudo-orthonormal frames"; tolerance = 0.0) do rng, t
        f = random_isometry(rng, t) * t.frame
        positive = f[:, t.eta .== 1.0]
        is_metric_pseudo_orthonormal(t.space, f) && is_metric_orthonormal(t.space, positive) &&
            is_metric_orthonormal(t.space, f) == all(==(1.0), t.eta) && !is_metric_pseudo_orthonormal(t.space, 1.001 * f)
    end,
    Check("Reciprocal frame"; tolerance = 1e-10) do rng, t
        f = basis_matrix(random_blade(rng, t, rand(rng, 1:regular_rank(t)); regular = true))
        x = get_reciprocal_frame(t.space, f)
        (relative_error(big_array(x)' * t.metric * f, eye(size(f, 2))), span_error(f, x))
    end,
    Check("Metric orthogonal bases"; tolerance = 1e-11) do rng, t
        f = basis_matrix(random_blade(rng, t, rand(rng, 1:regular_rank(t)); regular = true))
        errors = map((get_metric_orthogonal_basis, get_metric_orthogonal_basis_via_mgs)) do basis
            b = big_array(basis(t.space, f))
            g = b' * t.metric * b
            max(relative_error(g, Diagonal(g), map_size(t.metric) * norm(b)^2), span_error(f, b))
        end
        maximum(errors)
    end,
    # ------------------------------------------------------------------------------------------- isometries
    Check("Isometry predicates"; tolerance = 0.0) do rng, t
        a, n = random_isometry(rng, t), dimensions(t)
        is_isometry(t.space, a) && !is_isometry(t.space, a + 1e-3 * norm(a) * random_coordinates(rng, n, n)) &&
            is_isometry(t.space, 1.001 * a) == false && !is_anti_isometry(t.space, a)
    end,
    Check("Anti-isometries of metrics with p = q"; tolerance = 0.0,
          when = t -> is_regular(t) && sum(t.eta) == 0.0) do rng, t
        swap = [findall(==(-1.0), t.eta); findall(==(1.0), t.eta)][invperm([findall(==(1.0), t.eta); findall(==(-1.0), t.eta)])]
        is_anti_isometry(t.space, t.frame[:, swap] / t.frame)
    end,
    Check("Similarity ratio and scale"; tolerance = 1e-12) do rng, t
        a, s = random_isometry(rng, t), 0.2 + 3.0 * rand(rng)
        residual, sigma = get_similarity_map_ratio(t.space, s * a)
        similar, factor = is_similarity(t.space, s * a)
        size = map_size(t.metric) * norm(s * a)^2
        (similar, residual / size, relative_error(sigma, s^2, norm(s * a)^2), relative_error(factor, s^2, norm(s * a)^2),
         relative_error(estimate_similarity_scale(t.space, s * a), s, norm(s * a)^2),
         relative_error(estimate_similarity_scale_squared(t.space, s * a), s^2, norm(s * a)^2))
    end,
    Check("Generators and coefficients of bivectors"; tolerance = 1e-10) do rng, t
        c = coefficients_matrix(random_test_bivector(rng, t))
        l = big_array(c) * t.metric
        x = bivector_isometry_generator_from_coefficients_matrix(t.space, c)
        back = big_array(bivector_coefficients_from_isometry_generator_matrix(t.space, x))
        (relative_error(x, l, map_size(t.metric) * norm(c)), relative_error(back * t.metric, l, map_size(t.metric) * norm(c)),
         is_metric_skew_symmetric(t.space, x), !is_metric_skew_symmetric(t.space, eye(dimensions(t))))
    end,
    Check("Exponential of a generator"; tolerance = 1e-12) do rng, t
        l = generator_matrix(random_test_bivector(rng, t, 2.0))
        relative_error(exp_of_isometry_generator(t.space, l), reference_exp(l))
    end,
    Check("Logarithm of an exponential"; tolerance = 1e-10) do rng, t
        l = generator_matrix(random_test_bivector(rng, t, 1.0))
        r = Float64.(reference_exp(l))
        (relative_error(bivector_isometry_generator_matrix_from_rotor_matrix(t.space, r), l), is_bivector_exp(t.space, r),
         relative_error(generator_matrix(bivector_from_rotor_matrix(t.space, r)), l))
    end,
    Check("Reflections of an isometry matrix"; tolerance = 1e-11) do rng, t
        k = rand(rng, 0:dimensions(t))
        a = random_isometry(rng, t, k)
        f = similitude_from_isometry_matrix(t.space, a)
        # A product of k independent reflections cannot be written with fewer (Scherk).
        (relative_error(reference_isometry(t.metric, reflection_vectors_matrix(f)), a, norm(a)^2), !is_regular(t) || length(f) == k,
         iseven(length(f) - k))
    end,
    Check("Similitude of a similarity matrix"; tolerance = 1e-11) do rng, t
        a = random_isometry(rng, t)
        s = 0.2 + 2.0 * rand(rng)
        f = similitude_from_similarity_matrix(t.space, s * a)
        relative_error(Matrix(f), s * a, s * norm(a)^2)
    end,
    Check("Eigenspaces of a matrix"; tolerance = 1e-9) do rng, t
        n = dimensions(t)
        d = random_coordinates(rng, n) .+ 2.0 .* (1:n)
        x = random_orthogonal(rng, n) + 0.2 * random_coordinates(rng, n, n)
        a = x * (d .* inv(x))
        spaces = get_standard_eigenspaces(t.space, a)
        generalized = get_generalized_eigenspaces(t.space, a)
        size = cond(x) * norm(a)
        residual(p) = norm(a * basis_matrix(p[2]) - real(p[1]) * basis_matrix(p[2])) / size
        (length(spaces) == n, relative_error(sort(real.(first.(spaces))), sort(d), size), maximum(residual, spaces),
         sum(grade(p[2]) for p in generalized) == n, maximum(residual, generalized))
    end,
    Check("Eigenspaces of a defective matrix"; tolerance = 1e-7, when = t -> dimensions(t) >= 3) do rng, t
        n = dimensions(t)
        jordan = diagm([2.0; 2.0; collect(3.0:n)])
        jordan[1, 2] = 1.0
        q = random_orthogonal(rng, n)
        a = q * jordan * q'
        standard, generalized = get_standard_eigenspaces(t.space, a), get_generalized_eigenspaces(t.space, a)
        (sum(grade(p[2]) for p in standard) == n - 1, sum(grade(p[2]) for p in generalized) == n,
         maximum(span_error(basis_matrix(p[2]), a * basis_matrix(p[2])) for p in generalized))
    end,
    # ---------------------------------------------------------------------------------------- fits of frames
    Check("Isometry that fits a frame to a moved frame"; tolerance = 1e-8) do rng, t
        k = rand(rng, 1:regular_rank(t))
        f = basis_matrix(random_blade(rng, t, k; regular = true))
        r = Float64.(reference_exp(generator_matrix(random_test_bivector(rng, t))))
        a = get_optimal_frame_isometry_matrix(t.space, f, r * f)
        moved, b = align_bases(t.space, f, r * f)
        (relative_error(a * f, r * f), isometry_error(t.metric, a), relative_error(b * f, r * f), relative_error(moved, r * f),
         isometry_error(t.metric, b))
    end,
    Check("Rotation that fits a frame to a moved frame"; tolerance = 1e-8, when = is_regular) do rng, t
        f = basis_matrix(random_blade(rng, t, dimensions(t); regular = true))
        r = Float64.(reference_exp(generator_matrix(random_test_bivector(rng, t))))
        a = get_optimal_frame_rotation_matrix(t.space, f, r * f)
        (relative_error(a * f, r * f), isometry_error(t.metric, a), det(a) > 0)
    end,
    Check("Rotation that takes a subspace to another one"; tolerance = 1e-8, when = is_definite_space) do rng, t
        k = rand(rng, 1:dimensions(t))
        a, b = (basis_matrix(random_blade(rng, t, k; regular = true)) for _ in 1:2)
        r = get_optimal_subspace_rotation_matrix(t.space, a, b)
        (span_error(b, r * a), isometry_error(t.metric, r), det(r) > 0)
    end,
    # ------------------------------------------------------------------------------------------- factories
    Check("Basis vectors, scalars and pseudoscalars"; tolerance = 0.0) do rng, t
        s, n = t.space, dimensions(t)
        i, j = randperm(rng, n)[1:2]
        reduce(hcat, [basis_vector(s, k) for k in 1:n]) == I && basis_column_vectors(s, i, j) == eye(n)[:, [i, j]] &&
            exterior(basis_subspace(s, i, j; weight = 2.0)) == wedge_columns(eye(n)[:, [i, j]], 2.0) &&
            [length(basis_subspaces(s, k)) for k in 0:n] == binomial.(n, 0:n) && length(basis_subspaces(s)) == 2^n &&
            exterior(scalar(s, 2.5)) == unit_scalar(n, 2.5) && exterior(pseudoscalar(s, -1.5)) == wedge_columns(eye(n), -1.5) &&
            is_zero(scalar_zero(s)) && is_zero(vector_zero(s)) && grade(identity_similitude(s, 2.0)(pseudoscalar(s))) == n
    end,
    Check("Blades from vectors and from terms"; tolerance = 1e-13) do rng, t
        k, w = rand(rng, 1:dimensions(t)), 0.5 + rand(rng)
        b = basis_matrix(random_blade(rng, t, k)) * Diagonal(0.5 .+ rand(rng, k))
        e = wedge_columns(b, w)
        v = b[:, 1]
        terms = [collect(c) => Float64(w * det(big_array(b[collect(c), :]))) for c in combinations(dimensions(t), k)]
        (blade_error(subspace(t.space, b, w), e), blade_error(vector(t.space, v, w), wedge_columns(b[:, 1:1], w)),
         blade_error(subspace_from_blade_terms(t.space, Dict(terms)), e, 10.0))
    end,
    Check("Bivectors from vectors and blades"; tolerance = 1e-13) do rng, t
        a = random_blade(rng, t, 2)
        u, v = eachcol(get_weighted_basis_matrix(a))
        c = big_array(u) * v' / weight(a)
        c = c - c'
        (relative_error(coefficients_matrix(bivector_from_outer_product(t.space, u, v)), c * big(weight(a))),
         relative_error(coefficients_matrix(bivector_from_subspace(t.space, a)), c),
         relative_error(get_bivector_matrix(bivector_subspace_from_matrix(t.space, Float64.(c))), c),
         relative_error(coefficients_matrix(bivector_from_subspace_sum(t.space, [a, a])), 2c))
    end,
    Check("Hyperplanes from normals"; tolerance = 1e-13) do rng, t
        x = random_coordinates(rng, dimensions(t))
        h = hyperplane_from_normal(t.space, x, 1.5)
        (relative_error(get_euclidean_oriented_hyperplane_normal(h), 1.5 * x), norm(basis_matrix(h)' * x) / norm(x),
         grade(h) == dimensions(t) - 1)
    end,
    Check("Random objects"; tolerance = 1e-10) do rng, t
        s, n = t.space, dimensions(t)
        k = rand(rng, 0:n)
        r = random_orthonormal_matrix(s, rng)
        f = random_similitude(s, rng, 2, 1.5)
        (grade(random_subspace(s, k, rng)) == k, grade(random_vector(s, rng)) == 1, grade(random_hyperplane(s, rng)) == n - 1,
         isometry_error(t.metric, r), length(f) == 2, scaling_factor(f) == 1.5, isometry_error(t.metric, Matrix(f) / 1.5),
         is_metric_skew_symmetric(s, random_bivector_isometry_generator_matrix(s, rng)))
    end,
    Check("Coordinates in the canonical space"; tolerance = 1e-12) do rng, t
        s, n = t.space, dimensions(t)
        c = canonical_space(s)
        x, y = random_coordinates(rng, n), random_coordinates(rng, n)
        a, m = random_isometry(rng, t), map_size(t.metric)
        scale = m * cond(t.frame)
        d = Diagonal(big_array(get_metric_matrix_diagonal(c)))
        cx = big_array(map_to_canonical(s, x))
        (relative_error(dot(cx, d * map_to_canonical(s, y)), dot(x, t.metric * y), scale * n), relative_error(map_from_canonical(s, map_to_canonical(s, x)), x, cond(t.frame)),
         relative_error(map_operator_to_canonical(s, a) * map_to_canonical(s, x), map_to_canonical(s, a * x), cond(t.frame)^2 * norm(a) * norm(cx)),
         relative_error(map_bilinear_form_to_canonical(s, metric_matrix(s)), d, cond(t.frame)))
    end,
    Check("Conversion to a diagonal space"; tolerance = 1e-10) do rng, t
        k = symmetric_to_inertia(t.space)
        a = random_blade(rng, t, rand(rng, 0:dimensions(t)))
        f = similitude(t.space, random_normals(rng, t, 2), 1.2)
        x = random_coordinates(rng, dimensions(t))
        b = to_target(k, a)
        size = cond(t.frame)^2
        (k.is_isometry, relative_error(magnitude_squared(b), magnitude_squared(a), size * abs(weight(b))^2),
         blade_error(to_source(k, b), exterior(a), size), relative_error(to_source(k, to_target(k, f)(to_target(k, x))), f(x), size * norm(Matrix(f))),
         relative_error(map_transformation_to_source(k, map_transformation_to_target(k, Matrix(f))), Matrix(f), size))
    end,
    Check("Affine flats and spheres through points"; tolerance = 1e-10, when = is_euclidean_space) do rng, t
        s, n = t.space, dimensions(t)
        k = rand(rng, 1:n)
        q, c, radius = basis_matrix(random_blade(rng, t, k)), random_coordinates(rng, n), 0.5 + rand(rng)
        unit = [normalize(randn(rng, k)) for _ in 1:3k+3]
        unit[2] = -unit[1]  # so that the points do not coincide for k = 1
        points = [c + radius * q * u for u in unit]
        a, center, r = get_subspace_sphere(s, points)
        flat, mean = get_affine_flat_attitude_center(s, points)
        size = cond(reduce(hcat, unit))^2
        (relative_error(center, c, size), relative_error(r, radius, size), span_error(q, basis_matrix(a)), span_error(q, basis_matrix(flat)),
         relative_error(mean, sum(points) / length(points), size),
         k < n - 1 || k == n || begin
            normal = to_vector(get_affine_flat_normal_distance(s, points)[1])
            relative_error(abs(dot(normal, c)) / norm(normal), abs(get_affine_flat_normal_distance(s, points)[2]), size)
         end)
    end,
    Check("Errors for wrong arguments"; tolerance = 0.0) do rng, t
        s, n = t.space, dimensions(t)
        all(raises, (() -> subspace(s, zeros(n + 1, 1)), () -> vector(s, fill(NaN, n)), () -> inner_product(s, ones(n + 1), ones(n)),
            () -> bivector(s, ones(n, n)), () -> similitude(s, zeros(n)), () -> similitude_from_isometry_matrix(s, 2.0 * eye(n)), () -> basis_vector(s, 0),
            () -> basis_vector(s, n + 1), () -> rotation(s, scalar(s), 1.0), () -> scalar(s, Inf), () -> random_subspace(s, n + 1)))
    end,
]
