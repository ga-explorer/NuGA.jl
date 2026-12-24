# Checks of the blades.

random_grade(rng, t) = rand(rng, 0:dimensions(t))
euclidean_size(a::Subspace) = abs(weight(a))
# Size of a product in which the metric is used k times
product_size(t, k, blades...) = max(1.0, metric_size(t))^k * prod(euclidean_size, blades)

# A blade that is contained in `a`, from local coordinates
part_of(rng, a::Subspace, k) = subspace(base_space(a), basis_matrix(a) * random_orthogonal(rng, grade(a))[:, 1:k], 1.0)

"""The checks of the subspace suites, such as `"witt-subspace"`."""
const SUBSPACE_CHECKS = [
    Check("Construction from vectors"; tolerance = 1e-13) do rng, t
        k = rand(rng, 1:dimensions(t))
        b = random_coordinates(rng, dimensions(t), k)
        a = subspace(t.space, b, 1.5)
        q = basis_matrix(a)
        (blade_error(a, wedge_columns(b, 1.5), 10.0), norm(q' * q - I), is_valid(a), grade(a) == k, dual_subspace_dimensions(a) == dimensions(t) - k,
         blade_error(outer_product([vector(t.space, v) for v in spanning_vectors(a)]...), exterior(a)),
         blade_error(subspace(t.space, get_weighted_basis_matrix(a) / weight(a), weight(a)), exterior(a)))
    end,
    Check("Span of dependent vectors"; tolerance = 1e-10) do rng, t
        b = basis_matrix(random_blade(rng, t, rand(rng, 1:dimensions(t))))
        k = size(b, 2)
        a = subspace(t.space, [b b * random_coordinates(rng, k, 2)])
        (grade(a) == k, span_error(b, basis_matrix(a)), is_zero(outer_product([vector(t.space, v) for v in eachcol(b[:, [1:k; 1]])]...)))
    end,
    Check("Coordinates in the exterior algebra"; tolerance = 1e-13) do rng, t
        a = random_blade(rng, t, random_grade(rng, t))
        x = exterior(a)
        terms = get_ga_basis_scalar_dictionary(a)
        y = zeros(BigFloat, length(x))
        for (indices, c) in terms
            y[sum(i -> 1 << (i - 1), indices; init = 0)+1] = c
        end
        relative_error(y, x)
    end,
    Check("Magnitude and Gram determinant"; tolerance = 1e-12) do rng, t
        a = random_blade(rng, t, random_grade(rng, t))
        q, w = big_array(basis_matrix(a)), big(weight(a))
        g = q' * t.metric * q
        m = w^2 * (grade(a) == 0 ? big(1.0) : det(g))
        size = product_size(t, grade(a), a, a)
        (relative_error(metric_gram_matrix(a), g, metric_size(t)), relative_error(magnitude_squared(a), m, size),
         relative_error(squared(a), reverse_sign(grade(a)) * m, size), relative_error(magnitude(a)^2, abs(m), size),
         relative_error(hermitian_norm_squared(a), abs(m), size), relative_error((metric_volume(a) * w)^2, abs(m), size))
    end,
    Check("Test for a null subspace"; tolerance = 0.0) do rng, t
        k = rand(rng, 1:regular_rank(t))
        i, j = findfirst(==(1.0), t.eta), findfirst(==(-1.0), t.eta)
        !is_null(random_blade(rng, t, k; regular = true)) && (is_regular(t) || is_null(pseudoscalar(t.space))) &&
            (i === nothing || j === nothing || is_null(vector(t.space, t.frame[:, i] + t.frame[:, j])))
    end,
    Check("Involutions and inverse"; tolerance = 1e-11) do rng, t
        a = random_blade(rng, t, rand(rng, 0:regular_rank(t)); regular = true)
        x, k = exterior(a), grade(a)
        m = inner_product(a, a)
        (blade_error(~a, reverse_sign(k) * x), blade_error(ga_grade_involution(a), (-1)^k * x),
         blade_error(ga_clifford_conjugate(a), (-1)^k * reverse_sign(k) * x), blade_error(inv(a), x / big(m)),
         relative_error(inner_product(a, inv(a)), 1.0), relative_error(inner_product(a, get_reciprocal_subspace(a)), 1.0),
         relative_error(inner_product(a, ga_hermitian_conjugate(a)), abs(m)), relative_error(inner_product(a, ga_hermitian_inverse(a)), 1.0))
    end,
    # -------------------------------------------------------------------------------------------- products
    Check("Outer product"; tolerance = 1e-12) do rng, t
        a, b = random_blade(rng, t, random_grade(rng, t)), random_blade(rng, t, random_grade(rng, t))
        x = foldl(wedge_vector, eachcol(big_array(basis_matrix(b))); init = exterior(a)) * big(weight(b))
        blade_error(a ∧ b, x, product_size(t, 0, a, b))
    end,
    Check("Scalar product"; tolerance = 1e-12) do rng, t
        k = random_grade(rng, t)
        a, b = random_blade(rng, t, k), random_blade(rng, t, k)
        x = contract_blade(t.metric, a, exterior(b))[1]
        (relative_error(inner_product(a, b), x, product_size(t, k, a, b)), relative_error(weight(ga_sp(a, b)), x, product_size(t, k, a, b)),
         k == dimensions(t) || inner_product(a, random_blade(rng, t, k + 1)) == 0.0)
    end,
    Check("Contractions"; tolerance = 1e-11) do rng, t
        i, j = minmax(random_grade(rng, t), random_grade(rng, t))
        a, b = random_blade(rng, t, i), random_blade(rng, t, j)
        x = contract_blade(t.metric, a, exterior(b))
        # B ⌊ A is the reverse of Ã ⌋ B̃.
        y = reversed(contract_blade(t.metric, ~a, reversed(exterior(b))))
        size = product_size(t, i, a, b)
        (blade_error(left_contraction(a, b), x, size), blade_error(right_contraction(b, a), y, size), blade_error(symmetric_inner_product(a, b), x, size),
         i == j || is_zero(left_contraction(b, a)))
    end,
    Check("Contractions with a vector"; tolerance = 1e-12) do rng, t
        a, v = random_blade(rng, t, rand(rng, 1:dimensions(t))), random_coordinates(rng, dimensions(t))
        x = contract_vector(t.metric * v, exterior(a))
        size = product_size(t, 1, a) * norm(v)
        (blade_error(vector_left_contraction(a, v), x, size), blade_error(vector_right_contraction(a, v), (-1)^(grade(a) - 1) * x, size))
    end,
    Check("Exponential of a blade"; tolerance = 1e-12) do rng, t
        a = random_blade(rng, t, 2) * (1.0 / max(1.0, metric_size(t)))
        s, b = ga_exp(a)
        # In the plane A² is a number, so the series is a power series in it.
        sq, x = contract_blade(t.metric, a, exterior(a))[1], exterior(a)
        even = sum(sq^k / factorial(big(2k)) for k in 0:40)
        odd = sum(sq^k / factorial(big(2k + 1)) for k in 0:40)
        (relative_error(s, even, abs(even)), blade_error(b, odd * x))
    end,
    # ------------------------------------------------------------------------------------- duals, complements
    Check("Hodge dual"; tolerance = 1e-12) do rng, t
        a = random_blade(rng, t, random_grade(rng, t))
        n, d = dimensions(t), hodge_dual(a)
        volume = foldl(wedge_vector, eachcol(big_array(basis_matrix(d))); init = exterior(a)) * big(weight(d))
        (relative_error(volume, wedge_columns(eye(n), big(weight(a))^2)), norm(basis_matrix(a)' * basis_matrix(d)),
         blade_error(hodge_undual(d), exterior(a)))
    end,
    Check("Dual and undual"; tolerance = 1e-10) do rng, t
        a = random_blade(rng, t, random_grade(rng, t))
        x = contract_blade(t.metric, a, wedge_columns(eye(dimensions(t))))
        size = product_size(t, grade(a), a)
        # In a regular metric A ⌋ I⁻¹ is A ⌋ I times the weight of I⁻¹.
        dual = is_regular(t) ? blade_error(ga_dual(a), x * reverse_sign(dimensions(t)) / det(t.metric), size / abs(det(t.metric))) : raises(() -> ga_dual(a))
        back = is_regular(t) ? blade_error(ga_undual(ga_dual(a)), exterior(a)) : 0.0
        (blade_error(ga_undual(a), x, size), dual, back)
    end,
    Check("Metric complement"; tolerance = 1e-11) do rng, t
        k = rand(rng, 0:regular_rank(t))
        a = random_blade(rng, t, k; regular = true)
        c = complement(a, 1.5)
        gram = big_array(basis_matrix(a))' * t.metric * basis_matrix(c)
        (grade(c) == dimensions(t) - k, Float64(norm(gram)) / metric_size(t), weight(c) == 1.5 || k == dimensions(t),
         k in (0, dimensions(t)) || det([basis_matrix(a) basis_matrix(c)]) > 0, is_orthogonal_to(a, c))
    end,
    Check("Reciprocal basis"; tolerance = 1e-10) do rng, t
        a = random_blade(rng, t, rand(rng, 1:regular_rank(t)); regular = true)
        x = get_reciprocal_basis(a)
        (relative_error(big_array(x)' * t.metric * basis_matrix(a), eye(grade(a))), span_error(basis_matrix(a), x))
    end,
    # -------------------------------------------------------------------------- projections, reflections, maps
    Check("Projection and rejection of vectors"; tolerance = 1e-10) do rng, t
        a = random_blade(rng, t, rand(rng, 0:regular_rank(t)); regular = true)
        x, p = random_coordinates(rng, dimensions(t), 3), reference_projection(t.metric, basis_matrix(a))
        size = max(1.0, Float64(norm(p))) * norm(x)
        v = x[:, 1]
        (relative_error(get_projection_matrix(a), p, 1.0), relative_error(project_column_vectors(a, x), p * x, size), relative_error(project_vector(a, v), p * v, size),
         relative_error(reject_vector(a, v), v - p * v, size), relative_error(reflect_vector(a, v), 2 * p * v - v, size),
         relative_error(get_reflection_matrix(a), 2p - I))
    end,
    Check("Projection and rejection of blades"; tolerance = 1e-9) do rng, t
        k = rand(rng, 1:regular_rank(t))
        a, b = random_blade(rng, t, k; regular = true), random_blade(rng, t, rand(rng, 1:k))
        p = reference_projection(t.metric, basis_matrix(a))
        image(m) = wedge_columns(m * big_array(basis_matrix(b)), weight(b))
        size = max(1.0, Float64(norm(p)))^grade(b) * euclidean_size(b)
        v = vector(t.space, basis_matrix(b)[:, 1])
        (blade_error(project_subspace(a, b), image(p), size), blade_error(reject_subspace(a, b), image(I - p), size),
         blade_error(reflect_subspace(a, b), image(2p - I), size * 2^grade(b)), blade_error(project_subspace(a, v), wedge_columns(p * big_array(basis_matrix(v))) * weight(v), size))
    end,
    Check("Reflections of direct and dual blades"; tolerance = 1e-9) do rng, t
        m, b = random_blade(rng, t, rand(rng, 1:regular_rank(t)); regular = true), random_blade(rng, t, rand(rng, 1:dimensions(t)))
        r = 2 * reference_projection(t.metric, basis_matrix(m)) - I
        x = wedge_columns(r * big_array(basis_matrix(b)), weight(b))
        size, n = Float64(norm(r))^grade(b) * euclidean_size(b), dimensions(t)
        (blade_error(opns_reflect_in_opns_subspace(b, m), x, size), blade_error(opns_reflect_in_ipns_subspace(b, m), (-1)^grade(b) * x, size),
         blade_error(ipns_reflect_in_opns_subspace(b, m), (-1)^(grade(m) + n) * x, size),
         blade_error(ipns_reflect_in_ipns_subspace(b, m), (-1)^(grade(m) + grade(b)) * x, size))
    end,
    Check("Reflection in and projection on a hyperplane"; tolerance = 1e-10) do rng, t
        a, x = random_blade(rng, t, rand(rng, 1:dimensions(t))), random_normal(rng, t)
        h = reference_reflection(t.metric, x)
        image(m) = wedge_columns(m * big_array(basis_matrix(a)), weight(a))
        size = Float64(norm(h))^grade(a) * euclidean_size(a)
        (blade_error(reflect_in_hyperplane(a, x), image(h), size), blade_error(project_on_hyperplane(a, x), image((I + h) / 2), size))
    end,
    Check("Images under linear maps"; tolerance = 1e-11) do rng, t
        a, n = random_blade(rng, t, rand(rng, 1:dimensions(t))), dimensions(t)
        m, k = random_coordinates(rng, n, n), rand(rng, 1:n)
        image(m) = wedge_columns(big_array(m) * basis_matrix(a), weight(a))
        cut = Diagonal(Float64.((1:n) .> k))
        q, angle = random_orthogonal(rng, n)[:, 1:2], 2.0 * rand(rng)
        r = reference_exp(angle * (q[:, 2] * q[:, 1]' - q[:, 1] * q[:, 2]'))
        size = norm(m)^grade(a) * euclidean_size(a)
        (blade_error(map_using(a, m), image(m), size), blade_error(zero_out_first_rows(a, k), image(cut), euclidean_size(a)),
         blade_error(zero_out_last_rows(a, k), image(reverse(cut)), euclidean_size(a)), blade_error(rotate_using(a, [(q[:, 1], q[:, 2], angle)]), image(r)))
    end,
    # -------------------------------------------------------------------------------- set operations, factors
    Check("Join, meet and symmetric difference"; tolerance = 1e-9) do rng, t
        n = dimensions(t)
        q = random_coordinates(rng, n, n)
        while cond(q) > 20
            q = random_coordinates(rng, n, n)
        end
        i, j, k = rand(rng, 0:n), rand(rng, 0:n), rand(rng, 0:n)
        common, only_a, only_b = 1:min(i, n), 0, 0
        i, j = min(i, j), max(i, j)
        common, only_a, only_b = q[:, 1:i], q[:, i+1:j], q[:, j+1:max(j, k)]
        a, b = subspace(t.space, [common only_a]), subspace(t.space, [common only_b])
        u, m, d = join(a, b), meet(a, b), symmetric_difference(a, b)
        (grade(u) == max(j, k), i == 0 || grade(m) == i, i == 0 || span_error(basis_matrix(m), common), max(j, k) == 0 || span_error(basis_matrix(u), q[:, 1:max(j, k)]),
         i == 0 || max(j, k) == i || (grade(d) == max(j, k) - i ? norm(basis_matrix(m)' * basis_matrix(d)) : Inf),
         i == 0 ? is_zero(m) : contains(a, m) && contains(b, m) && contains(u, a))
    end,
    Check("Factors of a blade"; tolerance = 1e-10) do rng, t
        k = rand(rng, 1:regular_rank(t))
        a = random_blade(rng, t, k; regular = true)
        b = part_of(rng, a, rand(rng, 0:k))
        v = basis_matrix(a) * random_coordinates(rng, k)
        p = reference_projection(t.metric, basis_matrix(a))
        x = random_normal(rng, t)
        y = Float64.(p * x)
        size = euclidean_size(a)
        square = dot(y, Float64.(t.metric * y))
        usable = abs(square) > 0.05 * metric_size(t) * norm(x)^2
        (blade_error(factor_out(a, b) ∧ b, exterior(a)), blade_error(factor_out_vector(a, v) ∧ v, exterior(a)),
         !usable || blade_error(factor_out_projection_of_vector(a, x) ∧ y, exterior(a), size),
         !usable || relative_error(to_vector(inverse_projection_of_vector(a, x)), y / square, norm(x) / abs(square)))
    end,
    Check("Oblique decomposition of a vector"; tolerance = 1e-10) do rng, t
        k, n = rand(rng, 1:dimensions(t)-1), dimensions(t)
        a = random_blade(rng, t, k)
        b = subspace(t.space, basis_matrix(hodge_dual(a)) + 0.3 * random_coordinates(rng, n, n - k))
        v = random_coordinates(rng, n)
        x, y = decompose(a, v, b)
        (relative_error(x + y, v), span_error(basis_matrix(a), x) * norm(x), span_error(basis_matrix(b), y) * norm(y))
    end,
    Check("Containment, equality and orientation"; tolerance = 0.0) do rng, t
        k, n = rand(rng, 1:dimensions(t)-1), dimensions(t)
        a = random_blade(rng, t, k)
        r = random_orthogonal(rng, k)
        same = subspace(t.space, basis_matrix(a) * r, weight(a) * det(r))
        inside, outside = basis_matrix(a) * random_coordinates(rng, k), basis_matrix(hodge_dual(a))[:, 1]
        other = subspace(t.space, basis_matrix(a) + 1e-3 * [outside zeros(n, k - 1)], weight(a))
        a ≈ same && is_same_subspace(a, same) && is_same_span(a, same) && is_same_oriented_span(a, same) && is_negative_subspace(a, -same) &&
            is_same_unoriented_subspace(a, -same) && !is_same_subspace(a, -same) && !is_same_subspace(a, 1.01 * same) && !is_same_span(a, other) &&
            contains_vector(a, inside) && !contains_vector(a, inside + 1e-3 * outside) && contains(a, part_of(rng, a, 1)) && isapprox(get_relative_scale(2.0 * a, same), 2.0)
    end,
    # -------------------------------------------------------------------------------------- angles, distances
    Check("Principal angles and distances"; tolerance = 1e-7, when = is_euclidean_space) do rng, t
        n = dimensions(t)
        k = rand(rng, 1:n÷2)
        q = random_orthogonal(rng, n)
        # Angles from 1e-8 up to π/2
        angles = sort([rand(rng, (1e-8, 1e-3, 1.0)) * rand(rng) * pi / 2 for _ in 1:k])
        a = subspace(t.space, q[:, 1:k] * random_orthogonal(rng, k))
        b = subspace(t.space, (q[:, 1:k] .* cos.(angles)' + q[:, k+1:2k] .* sin.(angles)') * random_orthogonal(rng, k))
        s = sin.(angles)
        (relative_error(get_principal_angles(a, b), angles), relative_error(get_gap_distance(a, b), maximum(s)), relative_error(get_chordal_distance(a, b), norm(s)),
         relative_error(get_geodesic_distance(a, b), norm(angles) / sqrt(k)), relative_error(get_volume_overlap(a, b), prod(cos, angles)),
         relative_error(get_min_principal_angle(a, b), angles[1], 1e-8), relative_error(get_max_principal_angle(a, b), angles[end]),
         relative_error(get_frechet_variance(a, [b, b]), sum(abs2, s)))
    end,
    Check("Distance of blades"; tolerance = 1e-7) do rng, t
        k = random_grade(rng, t)
        a, b = random_blade(rng, t, k), random_blade(rng, t, k)
        near = with_weight(a, weight(a) * (1.0 + 1e-6))
        (relative_error(get_blade_distance(a, b), norm(exterior(a) - exterior(b)), 1.0), relative_error(get_blade_distance(a, near), norm(exterior(a) - exterior(near))))
    end,
    Check("Interpolation and mean of subspaces"; tolerance = 1e-8, when = is_euclidean_space) do rng, t
        n = dimensions(t)
        k = rand(rng, 1:n÷2)
        q, angles, s = random_orthogonal(rng, n), 1.2 .* rand(rng, k), rand(rng)
        point(x, w = 1.0) = subspace(t.space, q[:, 1:k] .* cos.(x * angles)' + q[:, k+1:2k] .* sin.(x * angles)', w)
        a, b = point(0.0, 2.0), point(1.0, 0.5)
        (blade_error(slerp(a, b, 0.0), exterior(a)), blade_error(slerp(a, b, 1.0), exterior(b)), blade_error(slerp(a, b, s), exterior(point(s, 2.0 * 0.25^s))),
         span_error(basis_matrix(point(0.5)), basis_matrix(get_karcher_mean([point(0.0), point(1.0)]))))
    end,
    Check("Constrained least squares"; tolerance = 1e-9) do rng, t
        n = dimensions(t)
        a = random_blade(rng, t, rand(rng, 1:n))
        m, b = random_coordinates(rng, 2n, n) + 2.0 * [eye(n); eye(n)], random_coordinates(rng, 2n)
        q = big_array(basis_matrix(a))
        mq = m * q
        x = q * ((mq' * mq) \ (mq' * b))
        exact = m * Float64.(x)
        (relative_error(solve_constrained_least_squares(a, m, b), x), relative_error(solve_constrained_total_least_squares(a, m, exact), x, 1.0))
    end,
    Check("Alignment by reflections and rotations"; tolerance = 1e-9, when = is_euclidean_space) do rng, t
        k = rand(rng, 1:dimensions(t))
        a, b = random_blade(rng, t, k), random_blade(rng, t, k)
        moved, f = align_with_subspace(a, b)
        axes, g = align_with_basis(a)
        (span_error(basis_matrix(b), Matrix(f) * basis_matrix(a)), blade_error(moved, exterior(f(a))), span_error(eye(dimensions(t))[:, 1:k], basis_matrix(axes)),
         blade_error(axes, exterior(g(a))), span_error(basis_matrix(b), basis_matrix(align_to(a, b))))
    end,
    Check("Local coordinates"; tolerance = 1e-12) do rng, t
        a = random_blade(rng, t, rand(rng, 1:dimensions(t)))
        y = random_coordinates(rng, grade(a))
        x = to_world_coordinates(a, y)
        (relative_error(to_local_coordinates(a, x), y, 1.0), relative_error(x, big_array(basis_matrix(a)) * y, 1.0),
         blade_error(randomize_basis(a, rng), exterior(a)))
    end,
    Check("Text"; tolerance = 0.0) do rng, t
        a = random_blade(rng, t, random_grade(rng, t))
        !isempty(to_ga_text(a)) && !isempty(to_ga_latex(a)) && to_ga_text(scalar_zero(t.space)) == "0"
    end,
    Check("Errors for wrong arguments"; tolerance = 0.0) do rng, t
        a, n = random_blade(rng, t, 1), dimensions(t)
        null = scalar_zero(t.space)
        all(raises, (() -> subspace(t.space, fill(Inf, n, 1)), () -> inv(null), () -> to_vector(pseudoscalar(t.space)), () -> get_bivector_matrix(a), () -> a + pseudoscalar(t.space),
                     () -> map_using(a, zeros(n + 1, n)), () -> factor_out(a, null), () -> with_weight(a, NaN), () -> a ∧ scalar(euclidean(n + 1))))
    end,
]
