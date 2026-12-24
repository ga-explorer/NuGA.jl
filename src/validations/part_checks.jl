# Checks of the parts Algebra, LinAlg, Signals and Symmetry.

# ------------------------------------------------------------------------------------------------- multivectors

"""Geometric product from the exterior algebra: `v x = v ∧ x + v ⌋ x` for each vector of the orthogonal frame."""
function reference_product(m, a::Vector{BigFloat}, b::Vector{BigFloat})
    n, result = size(m, 1), zeros(BigFloat, length(a))
    # e_S = e_i ∧ e_T = e_i e_T − e_i ⌋ e_T for the smallest i of S, so the products are found by recursion.
    cache = Dict{Int,Vector{BigFloat}}(0 => b)
    function left(s)
        haskey(cache, s) && return cache[s]
        i = trailing_zeros(s) + 1
        rest = s & (s - 1)
        y = left(rest)
        x = vector_times(m, i, y)
        unit = zeros(BigFloat, length(a))
        unit[rest+1] = 1
        for (j, c) in enumerate(contract_vector(m[:, i], unit))
            c == 0 || (x -= c * left(j - 1))
        end
        return cache[s] = x
    end
    for s in 0:(1<<n)-1
        a[s+1] == 0 || (result += a[s+1] * left(s))
    end
    return result
end

function vector_times(m, i, x)
    e = zeros(BigFloat, size(m, 1))
    e[i] = 1
    # v ∧ x is x ∧ v with the grade involution of x.
    return wedge_vector(by_grade(k -> (-1)^k, x), e) + contract_vector(m[:, i], x)
end

random_multivector(rng, ga) = Algebra.multivector(ga, random_coordinates(rng, 1 << Algebra.dimension(ga)))
coefficients(x) = Algebra.to_array(x)
grade_part(x, k) = by_grade(j -> j == k ? 1 : 0, x)
random_grade_part(rng, ga, k) = Algebra.grade(random_multivector(rng, ga), k)
geometric_algebra(t::TestSpace) = Algebra.GeometricAlgebra(Float64.(t.metric))

"""The checks of the suite `"algebra"`: multivectors against the exterior algebra and against the quadratic spaces."""
const ALGEBRA_CHECKS = [
    Check("Geometric product"; tolerance = 1e-13) do rng, t
        ga = geometric_algebra(t)
        x, y = random_multivector(rng, ga), random_multivector(rng, ga)
        p = reference_product(t.metric, big_array(coefficients(x)), big_array(coefficients(y)))
        relative_error(coefficients(x * y), p, norm(coefficients(x)) * norm(coefficients(y)) * max(1.0, metric_size(t))^dimensions(t))
    end,
    Check("Products by grade"; tolerance = 1e-13) do rng, t
        ga, n = geometric_algebra(t), dimensions(t)
        i, j = rand(rng, 0:n), rand(rng, 0:n)
        x, y = random_grade_part(rng, ga, i), random_grade_part(rng, ga, j)
        p = reference_product(t.metric, big_array(coefficients(x)), big_array(coefficients(y)))
        size = norm(coefficients(x)) * norm(coefficients(y)) * max(1.0, metric_size(t))^n
        q = reference_product(t.metric, big_array(coefficients(y)), big_array(coefficients(x)))
        part(k) = k < 0 ? zero(p) : grade_part(p, k)
        [relative_error(coefficients(actual), expected, size) for (actual, expected) in (
            (Algebra.op(x, y), part(i + j)), (Algebra.lcp(x, y), part(j - i)), (Algebra.rcp(x, y), part(i - j)), (Algebra.fdp(x, y), part(abs(i - j))),
            (Algebra.hip(x, y), min(i, j) == 0 ? zero(p) : part(abs(i - j))), (Algebra.cp(x, y), (p - q) / 2), (Algebra.acp(x, y), (p + q) / 2))]
    end,
    Check("Involutions, norm and duals"; tolerance = 1e-10) do rng, t
        ga, n = geometric_algebra(t), dimensions(t)
        x = random_multivector(rng, ga)
        c = big_array(coefficients(x))
        (relative_error(coefficients(~x), reversed(c)), relative_error(coefficients(Algebra.grade_involution(x)), by_grade(k -> (-1)^k, c)),
         relative_error(coefficients(Algebra.clifford_conjugate(x)), by_grade(k -> (-1)^k * reverse_sign(k), c)), relative_error(Algebra.enorm(x), norm(c)),
         !is_regular(t) || relative_error(coefficients(Algebra.undual(Algebra.dual(x))), c, cond(Float64.(t.metric))^2 * norm(c)))
    end,
    Check("Inverse and exponential"; tolerance = 1e-9) do rng, t
        ga = geometric_algebra(t)
        x, b = 3.0 * dimensions(t) + random_multivector(rng, ga), 0.3 * random_grade_part(rng, ga, 2)
        size = max(1.0, metric_size(t))^dimensions(t)
        one = unit_scalar(dimensions(t))
        series, term = one, one
        for k in 1:50
            term = reference_product(t.metric, term, big_array(coefficients(b))) / k
            series += term
        end
        (is_invertible_enough(x) ? relative_error(coefficients(x * inv(x)), one, size) : 0.0, relative_error(coefficients(exp(b)), series, Float64(norm(series)) * size))
    end,
    Check("Agreement with the quadratic space"; tolerance = 1e-9) do rng, t
        ga, s = geometric_algebra(t), t.space
        i, j = minmax(rand(rng, 0:dimensions(t)), rand(rng, 0:dimensions(t)))
        a, b = random_blade(rng, t, i), random_blade(rng, t, j)
        x, y = Algebra.multivector(ga, Float64.(exterior(a))), Algebra.multivector(ga, Float64.(exterior(b)))
        f = random_test_similitude(rng, t, rand(rng, 1:3), 1.0)
        normals = [Algebra.vector(ga, v) for v in eachcol(reflection_vectors_matrix(f))]
        v = Algebra.Versor(prod(normals))
        size = product_size(t, i, a, b)
        z = random_coordinates(rng, dimensions(t))
        (blade_error(a ∧ b, big_array(coefficients(Algebra.op(x, y))), size), blade_error(left_contraction(a, b), big_array(coefficients(Algebra.lcp(x, y))), size),
         relative_error(magnitude_squared(a), Algebra.norm_squared(x), product_size(t, i, a, a)),
         relative_error(coefficients(v(Algebra.vector(ga, z))), coefficients(Algebra.vector(ga, f(z))), matrix_size(Matrix(f))^2 * norm(z)))
    end,
    Check("Outermorphisms"; tolerance = 1e-12) do rng, t
        ga, n = geometric_algebra(t), dimensions(t)
        m, k = random_coordinates(rng, n, n), rand(rng, 1:n)
        b, w = random_coordinates(rng, n, k), Algebra.Outermorphism(ga, m)
        x = Algebra.multivector(ga, Float64.(wedge_columns(b)))
        (relative_error(coefficients(w(x)), wedge_columns(big_array(m) * b), norm(m)^k * norm(b)^k), relative_error(Algebra.determinant(w), det(big_array(m)), norm(m)^n))
    end,
]
is_invertible_enough(x) = cond(Algebra.left_product_matrix(x)) < 1e4

# ------------------------------------------------------------------------------- linear maps and dual quaternions

const L = LinAlg
random_quaternion(rng) = L.from_axis_angle(L.Quaternion, random_unit(rng, 3), 6.0 * rand(rng) - 3.0)
random_motion(rng) = L.motion(random_point(rng, 3), random_quaternion(rng))

"""The checks of the suite `"linalg"`."""
const LINALG_CHECKS = [
    Check("Rotation in the plane of two vectors"; tolerance = 1e-12) do rng, p
        u, v, x = random_unit(rng, p.n), random_unit(rng, p.n), random_coordinates(rng, p.n)
        w = normalize(v - dot(u, v) * u)
        angle = 3.0 * rand(rng)
        turn = Float64.(reference_exp(angle * plane_generator([u w])))
        a, b = L.from_spanning_vectors(L.PlanarRotation, u, v), L.from_spanning_vectors(L.PlanarRotation, u, v, angle)
        (relative_error(a(u), v), relative_error(b(x), turn * x), relative_error(L.to_matrix(b), turn), relative_error(L.to_matrix(L.reflections(b)), turn))
    end,
    Check("Orthogonal matrices as rotations and reflections"; tolerance = 1e-12) do rng, p
        q, r = random_orthogonal(rng, p.n), random_rotation(rng, p.n)
        (relative_error(L.to_matrix(L.orthogonal_factors(q)), q), relative_error(L.to_matrix(L.reflections_of(q)), q), relative_error(L.to_matrix(L.rotations_of(r)), r))
    end,
    Check("Scalings and symmetric matrices"; tolerance = 1e-12) do rng, p
        a, u, x, s = random_coordinates(rng, p.n, p.n), random_unit(rng, p.n), random_coordinates(rng, p.n), 0.5 + rand(rng)
        (relative_error(L.DirectionalScaling(u, s)(x), x + (s - 1.0) * dot(u, x) * u), relative_error(L.HyperplaneReflection(u)(x), x - 2.0 * dot(u, x) * u),
         relative_error(L.to_matrix(L.scalings_of(a + a')), a + a'))
    end,
    Check("Quaternions"; tolerance = 1e-13) do rng, p
        a, angle, x = random_unit(rng, 3), 6.0 * rand(rng) - 3.0, random_coordinates(rng, 3)
        q, r, s = L.from_axis_angle(L.Quaternion, a, angle), random_quaternion(rng), rand(rng)
        m = rodrigues(a, angle)
        (relative_error(q(x), m * x), relative_error(L.to_matrix(q), m), relative_error((q * r)(x), r(q(x))), relative_error(L.then(q, r)(x), r(q(x))),
         relative_error(L.to_rotation_vector(q), angle * a, 1.0), relative_error(L.slerp(L.from_axis_angle(L.Quaternion, a, 0.0), q, s)(x), rodrigues(a, s * angle) * x),
         relative_error(L.from_two_vectors(L.Quaternion, a, x)(a) * norm(x), x))
    end,
    Check("Dual quaternions"; tolerance = 1e-12) do rng, p
        f, g, x, s = random_motion(rng), random_motion(rng), random_point(rng, 3), rand(rng)
        a, c, angle, h = random_unit(rng, 3), random_point(rng, 3), 3.0 * rand(rng), rand(rng)
        y(m) = L.transform_points(m, x)
        turn(k) = c + rodrigues(a, k * angle) * (x - c) + k * h * angle * a
        w = L.screw(a, angle, h, c)
        (relative_error(y(f * g), L.transform_points(f, L.transform_points(g, x)), 1.0), relative_error(y(inv(f) * f), x, 1.0), relative_error(y(exp(log(f))), y(f), 1.0),
         relative_error(y(w), turn(1.0), 1.0), relative_error(y(w^s), turn(s), 1.0), relative_error(L.to_matrix(f)[1:3, :] * [x; 1.0], y(f), 1.0))
    end,
    Check("Points, lines and planes"; tolerance = 1e-10) do rng, p
        x, a, u, d = random_point(rng, 3), random_point(rng, 3), random_unit(rng, 3), rand(rng)
        line, plane = L.line_through(a, a + 2.0 * u), L.dual_plane(u, d)
        y = L.dual_point(x)
        (relative_error(L.distance_point_line(y, line), norm(cross(x - a, u)), 1.0), relative_error(abs(L.distance_point_plane(y, plane)), abs(dot(u, x) + d), 1.0),
         relative_error(L.distance_point_point(y, L.dual_point(a)), norm(x - a), 1.0))
    end,
]

# ------------------------------------------------------------------------------------------------------ signals

"""The checks of the suite `"signals"`."""
const SIGNAL_CHECKS = [
    Check("Rotations of a polar decomposition"; tolerance = 1e-12) do rng, p
        n, t = p.n, 6
        x = random_coordinates(rng, t, n)
        e = eye(n)[:, 1]
        r, s = Signals.polar_rotation_matrices(x, 1), Signals.polar_similarity_matrices(x, 1)
        a = matrices_by_time(r, t, n)
        b = matrices_by_time(s, t, n)
        maximum(1:t) do i
            v = x[i, :]
            max(relative_error(norm(v) * a[i] * e, v), relative_error(a[i]' * a[i], eye(n)), det(a[i]) > 0 ? 0.0 : Inf, relative_error(b[i], norm(v) * a[i]))
        end
    end,
    Check("Convolution, directly and with the FFT"; tolerance = 1e-12) do rng, p
        n = p.n
        x, h, dt = random_coordinates(rng, 9, n), random_coordinates(rng, 5, n), 0.1
        s = matrices_by_time(Signals.polar_similarity_matrices(h, 1), 5, n)
        direct = Signals.vv_convolve(x, h, dt, 1; method = :direct).y
        fast = Signals.vv_convolve(x, h, dt, 1; method = :fft).y
        (relative_error(fast, direct), convolution_error(direct, x, h, dt))
    end,
    Check("Sandwich spectrum"; tolerance = 1e-11) do rng, p
        x, dt = random_coordinates(rng, 8, p.n), 0.1
        times, f = Signals.planar_spectra_dft(x, dt, 0.0)
        relative_error(Signals.planar_inverse_dft(f, dt, 0.0; n = p.n), x)
    end,
]
matrices_by_time(x, t, n) = size(x) == (t, n, n) ? [x[i, :, :] for i in 1:t] : size(x) == (n, n, t) ? [x[:, :, i] for i in 1:t] : error("Unexpected size $(size(x)).")
# One of the two factors is turned into matrices: y(i) = Σ_j S_x(j) h(i − j) dt
function convolution_error(y, x, h, dt)
    s = matrices_by_time(Signals.polar_similarity_matrices(x, 1), size(x)...)
    z = zeros(size(x, 1) + size(h, 1) - 1, size(x, 2))
    for i in axes(x, 1), j in axes(h, 1)
        z[i+j-1, :] += dt * (s[i] * h[j, :])
    end
    return relative_error(y, z[axes(y, 1), :])
end

# ----------------------------------------------------------------------------------------------------- symmetry

const Y = Symmetry
random_complex(rng, sizes...) = complex.(random_coordinates(rng, sizes...), random_coordinates(rng, sizes...))
finite_groups(n) = [Y.cyclic_channel_shift(n), Y.cyclic_phase_shift(n), Y.quarter_turn(n), Y.dihedral(n), Y.dihedral_phase_shift_with_quarter_turn(n)]
reference_dft(n) = [cis(-2pi * j * k / n) / sqrt(n) for j in 0:n-1, k in 0:n-1]

"""The checks of the suite `"symmetry"`."""
const SYMMETRY_CHECKS = [
    Check("Averages over groups"; tolerance = 1e-12) do rng, p
        map([finite_groups(p.n); Y.special_orthogonal(p.n); Y.tops_torus(p.n)]) do g
            a = random_coordinates(rng, Algebra.dimension(g), Algebra.dimension(g))
            b = Y.average(g, a)
            # The average is the orthogonal projection on the matrices that commute with the group.
            [relative_error(Y.average(g, b), b, norm(a)); [relative_error(q * b, b * q, norm(a)) for q in Y.generators(g)]; abs(dot(a - b, b)) / norm(a)^2]
        end |> x -> reduce(vcat, x)
    end,
    Check("Dimension of the commutant"; tolerance = 0.0) do rng, p
        n = p.n
        Y.commutant_dimension(Y.cyclic_channel_shift(n)) == n && Y.commutant_dimension(Y.special_orthogonal(n)) == (n == 2 ? 2 : 1) &&
            Y.commutant_dimension(Y.dihedral(n)) == n ÷ 2 + 1
    end,
    Check("Fourier transforms"; tolerance = 1e-12) do rng, p
        n = p.n
        x, z = random_coordinates(rng, 7, n), random_complex(rng, n)
        f, s = reference_dft(n), Y.SequenceTransform(n)
        (relative_error(abs.(Y.dft_matrix(n)), abs.(f)), complex_error(Y.dft_matrix(n)' * Y.dft_matrix(n), eye(n)), complex_error(Y.idft(Y.dft(x)), x), complex_error(Y.inverse_joint_dft(Y.joint_dft(x)), x),
         complex_error(Y.synthesize(s, Y.analyze(s, z)), z), relative_error(norm(Y.analyze(s, z)), norm(z)))
    end,
    Check("Circulant operators"; tolerance = 1e-12) do rng, p
        n = p.n
        c, z = random_complex(rng, n), random_complex(rng, n)
        o = Y.CirculantOperator(c)
        a = [c[mod(i - j, n)+1] for i in 1:n, j in 1:n]
        (complex_error(o.matrix, a), complex_error(o(z), a * z), complex_error(Y.apply_via_sequences(o, z), a * z))
    end,
    Check("Polarization"; tolerance = 1e-12) do rng, p
        z = random_complex(rng, p.n)
        r = Y.polarization(z)
        a, b = Y.semi_axes(z)
        # The semi-axes of the ellipse Re(z e^{iωt}) are the singular values of [Re z  Im z].
        s = svdvals([real(z) imag(z)])
        (complex_error(Y.reconstruct(r), z), relative_error([a, b], s, 1.0), relative_error([Y.semi_major(r), Y.semi_minor(r)], s, 1.0))
    end,
    Check("Analytic signal"; tolerance = 1e-12) do rng, p
        t = 4 * p.n
        x = [cos(2pi * k * i / t + k * j) for i in 0:t-1, k in (3,), j in 1:p.n][:, 1, :]
        y = [cis(2pi * 3 * i / t + 3 * j) for i in 0:t-1, j in 1:p.n]
        complex_error(Y.analytic_signal(x), y)
    end,
]
complex_error(x, y) = size(x) == size(y) ? norm(x - y) / max(norm(y), floatmin()) : Inf
