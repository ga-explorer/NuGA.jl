# Checks that compare spaces with each other: the same geometry in other coordinates, difficult inputs, and large dimensions.

"""
    Representation

A space and the canonical space of the same signature, with the converter between their coordinates.
"""
struct Representation
    name::String
    t::TestSpace
    converter::SpaceConverter
    condition::Float64
end
Representation(t::TestSpace) = Representation(t.name, t, SpaceConverter(t.space, CanonicalQuadraticSpace(t.eta), inv(t.frame)), cond(t.frame))
Base.show(io::IO, r::Representation) = print(io, r.name)
NuGA.dimensions(r::Representation) = dimensions(r.t)

# The error of `operation` when it is done in the canonical space instead
function same_result(operation, r::Representation, size, arguments...)
    k = r.converter
    direct, other = operation(arguments...), operation(map(x -> to_target(k, x), arguments)...)
    return direct isa Real ? relative_error(other, direct, size) :
           direct isa Subspace ? blade_error(to_source(k, other), exterior(direct), size * euclidean_size(direct) + 1e-300) :
           relative_error(plain_matrix(to_source(k, other)), plain_matrix(direct), size)
end
plain_matrix(x::Similitude) = Matrix(x)
plain_matrix(x::Bivector) = coefficients_matrix(x)
plain_matrix(x::AbstractVecOrMat) = x

"""The checks of the suite `"cross-representation"`."""
const REPRESENTATION_CHECKS = [
    Check("The converter preserves the metric"; tolerance = 0.0) do rng, r
        r.converter.is_isometry
    end,
    Check("Products of blades"; tolerance = 1e-9) do rng, r
        t = r.t
        a, b = random_blade(rng, t, rand(rng, 1:regular_rank(t)); regular = true), random_blade(rng, t, rand(rng, 0:dimensions(t)))
        size = r.condition^2
        (same_result(magnitude_squared, r, size, a), same_result(squared, r, size, a), same_result((x, y) -> weight(ga_sp(x, y)), r, size * product_size(t, grade(a), a, b), a, b),
         same_result((x, y) -> magnitude_squared(x ∧ y), r, size * product_size(t, dimensions(t), a, b)^2, a, b),
         same_result((x, y) -> magnitude_squared(left_contraction(x, y)), r, size * product_size(t, dimensions(t), a, b)^2, a, b))
    end,
    Check("Projections and reflections of blades"; tolerance = 1e-9) do rng, r
        t = r.t
        a, x = random_blade(rng, t, rand(rng, 1:regular_rank(t)); regular = true), random_coordinates(rng, dimensions(t))
        size = r.condition^2 * matrix_size(get_projection_matrix(a)) * norm(x)
        (same_result(project_vector, r, size, a, x), same_result(reject_vector, r, size, a, x), same_result(reflect_vector, r, size, a, x))
    end,
    Check("Principal angles"; tolerance = 1e-7, when = r -> is_definite_space(r.t)) do rng, r
        t = r.t
        k = rand(rng, 1:regular_rank(t))
        a, b = random_blade(rng, t, k; regular = true), random_blade(rng, t, k; regular = true)
        x, y = get_principal_angles(a, b), get_principal_angles(to_target(r.converter, a), to_target(r.converter, b))
        relative_error(sort(x), sort(y), r.condition)
    end,
    Check("Bivectors"; tolerance = 1e-9) do rng, r
        a, b = random_test_bivector(rng, r.t), random_test_bivector(rng, r.t)
        size = r.condition^2
        (same_result(exp, r, size, a), same_result(commutator, r, size, a, b), same_result(inner_product, r, size, a, b), same_result(bch_combinator, r, size, a, b),
         same_result(killing_form, r, size, a, b), same_result(quad_blade_norm_squared, r, size, a), same_result(x -> is_simple_blade(x) ? 1.0 : 0.0, r, 1.0, a))
    end,
    Check("Similitudes"; tolerance = 1e-9) do rng, r
        t = r.t
        f, g = random_test_similitude(rng, t, 2), random_test_similitude(rng, t, 1)
        b, x, e = random_test_bivector(rng, t), random_coordinates(rng, dimensions(t)), exp(random_test_bivector(rng, t))
        size = r.condition^4 * matrix_size(Matrix(f))^2 * matrix_size(Matrix(g))^2
        (same_result((p, y) -> p(y), r, size, f, x), same_result(*, r, size, f, g), same_result(inv, r, size, f), same_result((p, c) -> p(c), r, size, f, b), same_result(log, r, size, e),
         same_result(p -> length(p) + 0.0, r, 1.0, f), same_result(p -> is_in_identity_component(p) ? 1.0 : 0.0, r, 1.0, f))
    end,
]

# --------------------------------------------------------------------------------------------- difficult inputs

"""A named subject of a given dimension for checks that make their own spaces."""
struct Plain
    name::String
    n::Int
end
Base.show(io::IO, p::Plain) = print(io, p.name)
NuGA.dimensions(p::Plain) = p.n

# e₁ and e₂ of an orthonormal frame
plane_generator(q) = q[:, 2] * q[:, 1]' - q[:, 1] * q[:, 2]'
boost(x, n) = (b = eye(n); b[1, 1] = b[n, n] = cosh(x); b[1, n] = b[n, 1] = sinh(x); b)

"""The checks of the suite `"robustness"`: inputs near the limits of the working precision."""
const ROBUSTNESS_CHECKS = [
    Check("Logarithm of rotations with small and nearly straight angles"; tolerance = 1e-14) do rng, p
        q, s = random_orthogonal(rng, p.n), EuclideanQuadraticSpace(p.n)
        g = plane_generator(q)
        map((1e-9, 1e-3, 1.0, pi - 1e-3, pi - 1e-9)) do angle
            r = I + sin(angle) * g + 2.0 * sin(angle / 2)^2 * g^2
            norm(bivector_isometry_generator_matrix_from_rotor_matrix(s, r) - angle * g) / p.n
        end
    end,
    Check("Logarithm of boosts with small and large rapidities"; tolerance = 1e-14) do rng, p
        s = minkowski(p.n)
        # From dimension 4 on, the logarithm of a large boost has the error of a matrix with the condition number exp(2x).
        condition(x) = p.n <= 3 ? 1.0 : exp(2x)
        map(x -> relative_error(bivector_isometry_generator_matrix_from_rotor_matrix(s, boost(x, p.n))[1, p.n], x) / condition(x), (1e-8, 1e-3, 1.0, 10.0))
    end,
    Check("Reflections of boosts"; tolerance = 1e-13) do rng, p
        s, h = minkowski(p.n), eye(p.n)
        h[1:p.n-1, 1:p.n-1] = random_orthogonal(rng, p.n - 1)
        map((1e-8, 1.0, 10.0)) do x
            f, a = similitude_from_isometry_matrix(s, boost(x, p.n)), boost(x, p.n) * h
            g = similitude_from_isometry_matrix(s, a)
            (length(f) == 2, length(g) <= p.n, relative_error(Matrix(f), boost(x, p.n), cosh(x)^2), relative_error(Matrix(g), a, cosh(x)^2))
        end |> collect
    end,
    Check("Reflections of large orthogonal matrices"; tolerance = 1e-13) do rng, p
        n = 15 * p.n
        q = random_orthogonal(rng, n)
        f = similitude_from_isometry_matrix(EuclideanQuadraticSpace(n), q)
        (length(f) == ((det(q) < 0) == isodd(n) ? n : n - 1), relative_error(Matrix(f), q))
    end,
    Check("Screw motions with small angles"; tolerance = 1e-13, when = p -> p.n >= 4) do rng, p
        s = galilean(4)
        map((1.0, 1e-4, 1e-8, 1e-12)) do x
            turn = [cos(x) -sin(x) 0.0 0.0; sin(x) cos(x) 0.0 0.0; 0.0 0.0 1.0 0.0; 0.3 -1.0 0.0 1.0]
            screw = turn + 2.0 * [i == 4 && j == 3 for i in 1:4, j in 1:4]
            f, g = similitude_from_isometry_matrix(s, turn), similitude_from_isometry_matrix(s, screw)
            (length(f) == 2, length(g) == 4, relative_error(Matrix(f), turn), relative_error(Matrix(g), screw))
        end |> collect
    end,
    Check("Isometries that need two more reflections"; tolerance = 1e-13) do rng, p
        # exp(u ∧ v) for orthogonal null vectors: rank(A − I) is 2, but all vectors of the image are null.
        s, x = from_signature(2, 2), 0.2 + rand(rng)
        u, v = [1.0, 0.0, 1.0, 0.0], [0.0, 1.0, 0.0, 1.0]
        a = I + x * (u * v' - v * u') * metric_matrix(s)
        b = [1.0 0.0 0.0; 0.0 1.0 0.0; x x 1.0]
        f, g = similitude_from_isometry_matrix(s, a), similitude_from_isometry_matrix(from_signature(1, 1, 1), b)
        (length(f) == 4, length(g) == 4, relative_error(Matrix(f), a), relative_error(Matrix(g), b))
    end,
    Check("Reciprocal frame of nearly dependent vectors"; tolerance = 1e-8) do rng, p
        b = random_coordinates(rng, p.n + 1, 3)
        b[:, 3] = b[:, 1] + 1e-6 * b[:, 3]
        cond(b[:, 1:2]) < 20 || return true
        relative_error(big_array(get_reciprocal_frame(EuclideanQuadraticSpace(p.n + 1), b))' * b, eye(3))
    end,
    Check("Projection on subspaces near the radical"; tolerance = 1e-10) do rng, p
        s, b, angle = from_signature(p.n, 0, 2), random_coordinates(rng, p.n + 2, 2), rand(rng, (1e-2, 1e-3))
        b[1:p.n, :] *= angle
        cond(b[1:p.n, :]) * cond(b[p.n+1:end, :]) < 100 || return true
        q = basis_matrix(subspace(s, b))
        relative_error(get_projection_matrix(subspace(s, b)) * q, q)
    end,
    Check("Determinants of very large and very small matrices"; tolerance = 1e-12) do rng, p
        a = random_coordinates(rng, p.n, p.n)
        l, s = logabsdet(a)
        map((-290, -170, 0, 155, 300)) do e
            d = NuGA.from_square_matrix(a * 10.0^e)
            (sign(d) == s, abs(NuGA.log_abs(d) - l - p.n * e * log(10.0)) / max(1.0, abs(p.n * e)))
        end |> collect
    end,
    Check("Inner products with cancellation"; tolerance = 1e-15) do rng, p
        # Nearly null vectors: the terms of the sum are 1e8 times larger than the result.
        u = [random_coordinates(rng, p.n - 1); 0.0]
        u[p.n] = norm(u) * (1.0 + 1e-8)
        s = minkowski(p.n)
        relative_error(norm_squared(s, u), dot(big_array(u), metric_matrix(s) * big_array(u)))
    end,
    Check("Centre and radius of rounds far from the origin"; tolerance = 1.0) do rng, p
        n = min(p.n, 4)
        map((Geometry.CanonicalCGaGeometricSpace, Geometry.WittCGaGeometricSpace)) do model
            g, distance = model(n), rand(rng, (1.0, 1e3, 1e5))
            c, q = distance * normalize(randn(rng, n)), random_orthogonal(rng, n)[:, 1:rand(rng, 1:n)]
            r2 = 0.5 + rand(rng)
            d = Geometry.decode_opns_round(g, Geometry.opns_round(g, c, subspace(EuclideanQuadraticSpace(n), q), r2))
            # A frame that is nearly orthogonal to the centre has points that are farther away.
            limit = 4e-14 * distance * (1.0 + 1.0 / max(norm(q' * c) / distance, 1.0 / distance))
            (norm(Geometry.center(d) - c) / limit, abs(Geometry.squared_radius(d) - r2) / (limit * distance))
        end |> collect
    end,
]

# -------------------------------------------------------------------------------------------- large dimensions

"""The spaces of the suite `"large-dimensions"`."""
function large_test_spaces(n::Integer, rng::AbstractRNG)
    q = n ÷ 2
    # The references are in Float64 here, so the metric is not stored in BigFloat.
    result = Pair{String,Space}["Euclidean" => EuclideanQuadraticSpace(n), "Minkowski" => minkowski(n), "Split" => from_signature(n - q, q),
        "Minkowski (Sylvester, dense frame)" => to_sylvester_space(minkowski(n), random_orthogonal(rng, n)),
        "Minkowski (Witt)" => minkowski(WittQuadraticSpace, n), "Split (Witt)" => WittQuadraticSpace(n - q, q)]
    n >= 3 && push!(result, "Degenerate" => from_signature(n - 1 - n ÷ 4, n ÷ 4, 1))
    return [LargeSpace(name, s) for (name, s) in result]
end
struct LargeSpace
    name::String
    space::Space
end
Base.show(io::IO, t::LargeSpace) = print(io, t.name)
NuGA.dimensions(t::LargeSpace) = dimensions(t.space)

float_error(x, y, size = 1.0) = norm(x - y) / max(norm(y), size)
# A bivector whose coefficient matrix has the largest singular value 0.5
large_bivector(rng, s) = (c = coefficients_matrix(random_bivector(s, rng)); bivector(s, c * (0.5 / opnorm(c))))

"""The checks of the suite `"large-dimensions"`, with references in `Float64`."""
const LARGE_CHECKS = [
    Check("Projection, join, meet and complement"; tolerance = 1e-9) do rng, t
        s, n, m = t.space, dimensions(t), metric_matrix(t.space)
        k = max(1, n ÷ 2)
        a, b = random_subspace(s, k, rng), random_subspace(s, n - k, rng)
        x, y = (random_subspace(s, 3n ÷ 4, rng) for _ in 1:2)
        p, q, c = get_projection_matrix(a), basis_matrix(a), complement(a)
        (float_error(p * p, p, norm(p)^2), float_error(p * q, q), grade(a ∧ b) == n, grade(meet(x, y)) == max(0, 2 * (3n ÷ 4) - n), norm(q' * m * basis_matrix(c)) / norm(m))
    end,
    Check("Exponential and logarithm of a bivector"; tolerance = 1e-8) do rng, t
        s, m = t.space, metric_matrix(t.space)
        b = large_bivector(rng, s)
        r = exp_as_matrix(b)
        (float_error(r, exp(generator_matrix(b))), float_error(r' * m * r, m, norm(r)^2), float_error(generator_matrix(bivector_from_rotor_matrix(s, r)), generator_matrix(b)))
    end,
    Check("Decomposition into blades"; tolerance = 1e-8) do rng, t
        b = large_bivector(rng, t.space)
        float_error(sum(coefficients_matrix(bivector_from_subspace(t.space, a)) for a in decompose_to_blades(b)), coefficients_matrix(b))
    end,
    Check("Similitudes"; tolerance = 1e-8) do rng, t
        s, n = t.space, dimensions(t)
        r = exp_as_matrix(large_bivector(rng, s))
        f, x = similitude_from_isometry_matrix(s, r), random_coordinates(rng, n, min(n, 8))
        (length(f) <= n, float_error(Matrix(f), r), float_error(f(x), r * x), float_error(Matrix(f * inv(f)), eye(n)), float_error(exp_as_matrix(log(f)), r))
    end,
    Check("Isometry that fits a frame to a moved frame"; tolerance = 1e-7) do rng, t
        s, n = t.space, dimensions(t)
        r, f = exp_as_matrix(large_bivector(rng, s)), basis_matrix(random_subspace(s, max(1, n ÷ 2), rng))
        a = get_optimal_frame_isometry_matrix(s, f, r * f)
        (float_error(a * f, r * f), is_isometry(s, a))
    end,
]
