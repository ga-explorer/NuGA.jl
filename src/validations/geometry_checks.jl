# Checks of the projective and conformal models against closed formulas of Euclidean geometry.

using ..NuGA.Geometry: GeometricModel, PGaGeometricSpace, CanonicalCGaGeometricSpace, WittCGaGeometricSpace, CGaGeometricSpace, AffineSubspace
const G = Geometry

"""A geometric model with its name."""
struct TestModel{M<:GeometricModel}
    name::String
    model::M
end
Base.show(io::IO, t::TestModel) = print(io, t.name)
NuGA.dimensions(t::TestModel) = dimensions(t.model)
euclidean_base(t::TestModel) = G.euclidean_space_base(t.model)

test_models(suite::AbstractString, n::Integer) =
    suite == "pga" ? [TestModel("PGA", PGaGeometricSpace(n))] :
    [TestModel("CGA (canonical)", CanonicalCGaGeometricSpace(n)), TestModel("CGA (Witt)", WittCGaGeometricSpace(n))]

is_3d(t) = dimensions(t) == 3
is_2d(t) = dimensions(t) == 2
random_unit(rng, n) = normalize(randn(rng, n))
random_point(rng, n) = 2.0 .* random_coordinates(rng, n)
random_attitude(rng, t, k, w = 1.0) = subspace(euclidean_base(t), random_orthogonal(rng, dimensions(t))[:, 1:k], w)

function random_rotation(rng, n)
    q = random_orthogonal(rng, n)
    det(q) < 0 && (q[:, 1] .*= -1.0)
    return q
end
cross_matrix(a) = [0.0 -a[3] a[2]; a[3] 0.0 -a[1]; -a[2] a[1] 0.0]
rodrigues(a, angle) = Float64.(reference_exp(angle * cross_matrix(a)))

# The image of a point under a versor of a model, decoded without the decoders of the library
function moved_point(t::TestModel{<:PGaGeometricSpace}, f, x)
    # A blade of grade n is a point: the only (x, 1) that is orthogonal to its covectors
    b = basis_matrix(f(G.point(t.model, x)))
    y = nullspace(b')[:, 1]
    return y[1:end-1] / y[end]
end
function moved_point(t::TestModel{<:CGaGeometricSpace}, f, x)
    y = to_vector(f(G.point(t.model, x)))
    p = to_vector(G.ei(t.model))
    e = [to_vector(G.euclidean_subspace(t.model, vector(euclidean_base(t), v))) for v in eachcol(eye(dimensions(t)))]
    m = metric_matrix(G.minkowski_space_base(t.model))
    return [dot(v, m * y) for v in e] / -dot(p, m * y)
end

# The error of a versor on random points, compared with the map of ℝⁿ
motion_error(rng, t, f, map; count = 3) = maximum(1:count) do _
    x = random_point(rng, dimensions(t))
    y = map(x)
    relative_error(moved_point(t, f, x), y, 1.0 + norm(x)^2)
end

"""The checks of rigid motions, which are the same for the projective and the conformal model."""
const MOTION_CHECKS = [
    Check("Translation"; tolerance = 1e-11) do rng, t
        a, b = random_point(rng, dimensions(t)), random_point(rng, dimensions(t))
        (motion_error(rng, t, G.translation(t.model, a), x -> x + a), motion_error(rng, t, G.translation_from_points(t.model, a, b), x -> x + b - a))
    end,
    Check("Rotation about the origin"; tolerance = 1e-11) do rng, t
        n, angle = dimensions(t), 3.0 * rand(rng)
        r, q = random_rotation(rng, n), random_orthogonal(rng, n)
        turn = Float64.(reference_exp(angle * plane_generator(q)))
        plane = subspace(euclidean_base(t), q[:, 1:2])
        (motion_error(rng, t, G.euclidean_rotation(t.model, r), x -> r * x), motion_error(rng, t, G.euclidean_rotation_from_plane_angle(t.model, plane, angle), x -> turn * x),
         motion_error(rng, t, G.euclidean_rotation_from_plane_angle(t.model, 2.0 * q[:, 1], q[:, 1] + q[:, 2], angle), x -> turn * x))
    end,
    Check("Reflections"; tolerance = 1e-10) do rng, t
        u, d, c = random_unit(rng, dimensions(t)), 2.0 * rand(rng) - 1.0, random_point(rng, dimensions(t))
        plane = G.hyper_plane_reflection(t.model, u, d)
        # The two models have opposite signs of the distance.
        s = t.model isa PGaGeometricSpace ? -1.0 : 1.0
        (min(motion_error(rng, t, plane, x -> x - 2.0 * (dot(u, x) - d) * u), motion_error(rng, t, plane, x -> x - 2.0 * (dot(u, x) + d) * u)),
         motion_error(rng, t, plane, x -> x - 2.0 * (dot(u, x) - s * d) * u) < 1e-10 || motion_error(rng, t, plane, x -> x - 2.0 * (dot(u, x) + s * d) * u) < 1e-10,
         motion_error(rng, t, G.point_reflection(t.model, c), x -> 2.0 * c - x))
    end,
    Check("Glide reflection and alignment of planes"; tolerance = 1e-10) do rng, t
        n = dimensions(t)
        q, a, d, e = random_orthogonal(rng, n), random_unit(rng, n), rand(rng), -rand(rng)
        u, shift = q[:, 1], rand(rng) * q[:, 2]
        mirror, f = G.hyper_plane_reflection(t.model, u, d), G.motor_to_align_planes(t.model, u, d, a, e)
        # The motion that aligns the planes turns the reflection in the first into the reflection in the second.
        (motion_error(rng, t, G.glide_reflection(t.model, u, d, shift), x -> moved_point(t, mirror, x) + shift),
         relative_error(Matrix(f(mirror)), Matrix(G.hyper_plane_reflection(t.model, a, e)), matrix_size(Matrix(f))^2), iseven(length(f)))
    end,
    Check("Rotation about a point of the plane"; tolerance = 1e-10, when = is_2d) do rng, t
        c, angle = random_point(rng, 2), 6.0 * rand(rng) - 3.0
        r = [cos(angle) -sin(angle); sin(angle) cos(angle)]
        motion_error(rng, t, G.euclidean_rotation_around_point_2d(t.model, c, angle), x -> c + r * (x - c))
    end,
    Check("Rotations and screws in space"; tolerance = 1e-10, when = is_3d) do rng, t
        c, a, angle, h = random_point(rng, 3), random_unit(rng, 3), 6.0 * rand(rng) - 3.0, 2.0 * rand(rng)
        r = rodrigues(a, angle)
        q = LinAlg.from_axis_angle(LinAlg.Quaternion, a, angle)
        turn = G.euclidean_rotation_around_axis_3d(t.model, c, 2.0 * a, angle)
        (motion_error(rng, t, turn, x -> c + r * (x - c)), motion_error(rng, t, G.screw_motion_3d(t.model, c, a, angle, h), x -> c + r * (x - c) + h * a),
         motion_error(rng, t, G.euclidean_rotation_from_quaternion_3d(t.model, q), x -> r * x),
         motion_error(rng, t, G.motor_from_dual_quaternion_3d(t.model, LinAlg.motion(c, q)), x -> r * x + c),
         motion_error(rng, t, G.line_reflection_3d(t.model, c, a), x -> c + 2.0 * dot(a, x - c) * a - (x - c)))
    end,
]

"""The checks of the suite `"pga"`, besides the rigid motions."""
const PGA_CHECKS = [
    Check("Points, planes and flats"; tolerance = 1e-10) do rng, t
        n, g = dimensions(t), t.model
        c, x, k = random_point(rng, n), random_point(rng, n), rand(rng, 1:n-1)
        a = random_attitude(rng, t, k)
        flat = basis_matrix(G.flat(g, c, a))
        inside = [c + basis_matrix(a) * random_coordinates(rng, k); 1.0]
        outside = [c + basis_matrix(hodge_dual(a))[:, 1]; 1.0]
        # The vectors of a blade are the covectors of the hyperplanes that contain the flat.
        (norm(basis_matrix(G.point(g, x))' * [x; 1.0]) / norm([x; 1.0]), size(flat, 2) == n - k, norm(flat' * inside) / norm(inside), norm(flat' * outside) > 1e-3)
    end,
    Check("Flat through points"; tolerance = 1e-9) do rng, t
        n = dimensions(t)
        points = [random_point(rng, n) for _ in 1:rand(rng, 1:n)]
        length(points) == 1 || cond(reduce(hcat, [p - points[1] for p in points[2:end]])) < 50 || return true
        b = basis_matrix(G.flat_from_points(t.model, points))
        (size(b, 2) == n + 1 - length(points), maximum(norm(b' * [p; 1.0]) / norm([p; 1.0]) for p in points))
    end,
    Check("Logarithm and interpolation of motors"; tolerance = 1e-9, when = is_3d) do rng, t
        g, c, a = t.model, random_point(rng, 3), random_unit(rng, 3)
        angle, h, s = 2.5 * rand(rng), rand(rng), rand(rng)
        f = G.euclidean_rotation_around_axis_3d(g, c, a, angle)
        part = G.motor_interpolate(g, identity_similitude(G.galilean_space_base(g)), G.screw_motion_3d(g, c, a, angle, h), s)
        (relative_error(Matrix(G.motor_from_bivector(g, G.bivector_from_motor(g, f))), Matrix(f)), motion_error(rng, t, part, x -> c + rodrigues(a, s * angle) * (x - c) + s * h * a))
    end,
]

# A point on the round or flat with the given data
round_point(rng, c, a, r2) = c + sqrt(r2) * basis_matrix(a) * random_unit(rng, grade(a))
conformal(t, x) = to_vector(G.point(t.model, x))
# How far a point is from the null space of an OPNS blade
opns_residual(t, blade, x) = span_error(basis_matrix(blade), reshape(conformal(t, x), :, 1))
ipns_residual(t, blade, x) = (p = conformal(t, x); norm(basis_matrix(blade)' * metric_matrix(base_space(blade)) * p) / norm(p))

"""The checks of the suite `"cga"`, besides the rigid motions."""
const CGA_CHECKS = [
    Check("Points are null vectors with the distance as inner product"; tolerance = 1e-13) do rng, t
        x, y = random_point(rng, dimensions(t)), random_point(rng, dimensions(t))
        m = metric_matrix(G.minkowski_space_base(t.model))
        p, q = big_array(conformal(t, x)), big_array(conformal(t, y))
        size = Float64(norm(p) * norm(q))
        (relative_error(dot(p, m * p), 0.0, norm(p)^2), relative_error(-2 * dot(p, m * q), norm(x - y)^2, size), relative_error(dot(p, m * to_vector(G.ei(t.model))), -1.0))
    end,
    Check("Points on flats and rounds"; tolerance = 1e-11) do rng, t
        n, g = dimensions(t), t.model
        c, k, r2 = random_point(rng, n), rand(rng, 1:n), 0.2 + 2.0 * rand(rng)
        a = random_attitude(rng, t, k)
        x, y, z = round_point(rng, c, a, r2), round_point(rng, c, a, 2.0), c + 1.1 * sqrt(r2) * random_unit(rng, n)
        (opns_residual(t, G.opns_round(g, c, a, r2), x), ipns_residual(t, G.ipns_round(g, c, a, r2), x), opns_residual(t, G.opns_flat(g, c, a), y), ipns_residual(t, G.ipns_flat(g, c, a), y),
         opns_residual(t, G.opns_tangent(g, c, a), c), opns_residual(t, G.opns_round(g, c, a, r2), z) > 1e-4)
    end,
    Check("Blades through points"; tolerance = 1e-9) do rng, t
        n, g = dimensions(t), t.model
        c, k, r = random_point(rng, n), rand(rng, 1:n), 0.5 + rand(rng)
        a = random_attitude(rng, t, k)
        points = [round_point(rng, c, a, r^2) for _ in 1:k+1]
        simplex = reduce(hcat, [p - points[1] for p in points[2:end]])
        cond(simplex) < 50 && norm(simplex[:, 1]) > 0.2 || return true
        d = G.decode_opns_round(g, G.opns_real_round(g, points))
        flat = G.opns_flat_from_points(g, points)
        (relative_error(G.center(d), c, 10.0), relative_error(G.squared_radius(d), r^2, 10.0), span_error(basis_matrix(a), basis_matrix(G.get_vga_attitude(d))), G.is_opns_flat(g, flat),
         maximum(opns_residual(t, flat, p) for p in points), maximum(ipns_residual(t, G.ipns_real_round(g, points), p) for p in points))
    end,
    Check("Decoders invert the encoders"; tolerance = 1e-9) do rng, t
        n, g = dimensions(t), t.model
        errors = Float64[]
        for encoding in ("opns", "ipns"), shape in ("direction", "flat", "tangent", "round")
            c, k, w = random_point(rng, n), rand(rng, 1:(shape == "direction" ? n : n - 1)), 0.5 + rand(rng)
            r2 = shape == "round" ? rand(rng, [-1.0, 1.0]) * (0.2 + rand(rng)) : 0.0
            a = random_attitude(rng, t, k)
            f(name) = getfield(G, Symbol(name))
            blade = f("$(encoding)_$shape")(g, (shape == "direction" ? () : (c,))..., a, (shape == "round" ? (r2,) : ())..., w)
            for d in (f("decode_$(encoding)_$shape")(g, blade), f("decode_$(encoding)_blade")(g, blade))
                attitude = G.get_vga_attitude(d)
                push!(errors, lowercase(string(G.kind(d))) == shape ? 0.0 : Inf, blade_error(attitude, w * exterior(a)), blade_error(f("get_$(encoding)_blade")(d), exterior(blade)))
                # A flat has no unique centre; the decoder gives the point nearest to the origin.
                q = basis_matrix(a)
                shape == "direction" || push!(errors, relative_error(G.center(d), shape == "flat" ? c - q * (q' * c) : c, 1.0))
                shape == "round" && push!(errors, relative_error(G.squared_radius(d), r2, 1.0))
            end
            push!(errors, error_value(f("is_$(encoding)_$shape")(g, blade)), error_value(f("is_same_$(encoding)_$shape")(g, blade, blade)))
        end
        errors
    end,
    Check("Hyperplanes and hyperspheres"; tolerance = 1e-10) do rng, t
        n, g = dimensions(t), t.model
        u, d, c, r2 = random_unit(rng, n), rand(rng), random_point(rng, n), 0.3 + rand(rng)
        plane, sphere = G.ipns_hyper_plane(g, u, d), G.ipns_hyper_sphere(g, c, r2)
        x = random_point(rng, n)
        (ipns_residual(t, plane, x - (dot(u, x) - d) * u), ipns_residual(t, sphere, c + sqrt(r2) * u), relative_error(G.decode_ipns_hyper_sphere_center(g, sphere), c, 1.0),
         relative_error(G.decode_ipns_hyper_sphere_squared_radius(g, sphere), r2, 1.0), relative_error(G.decode_opns_hyper_sphere_center(g, ga_undual(sphere)), c, 1.0),
         relative_error(G.opns_flat_distance_to_point(g, ga_undual(plane), x), abs(dot(u, x) - d), 1.0), G.is_ipns_hyper_plane(g, plane), G.is_ipns_hyper_sphere(g, sphere))
    end,
    Check("Similarities of Euclidean space"; tolerance = 1e-10) do rng, t
        n, g = dimensions(t), t.model
        s, c, h = 0.3 + 2.0 * rand(rng), random_point(rng, n), random_orthogonal(rng, n)
        f = similitude_from_isometry_matrix(euclidean_base(t), h, s)
        (motion_error(rng, t, G.scaling(g, s), x -> s * x), motion_error(rng, t, G.scaling(g, c, s), x -> c + s * (x - c)), motion_error(rng, t, G.dilation(g, s, c), x -> c + s * (x - c)),
         motion_error(rng, t, G.euclidean_similitude(g, f), x -> s * h * x))
    end,
    Check("Conformal maps"; tolerance = 1e-9) do rng, t
        n, g = dimensions(t), t.model
        c, r2, v = random_point(rng, n), 0.5 + rand(rng), 0.2 * random_point(rng, n)
        invert(y) = y / sum(abs2, y)
        a, b, k = random_point(rng, n), random_point(rng, n), 0.2 + rand(rng)
        f = G.loxodromic_transformation(g, a, b, k)
        (motion_error(rng, t, G.spherical_inversion(g, c, r2), x -> c + r2 * invert(x - c)),
         min(motion_error(rng, t, G.transversion(g, v), x -> invert(invert(x) + v)), motion_error(rng, t, G.transversion(g, v), x -> invert(invert(x) - v))) < 1e-9 ||
             transversion_error(t, v),
         relative_error(moved_point(t, f, a), a, 1.0 + norm(a)^2), relative_error(moved_point(t, f, b), b, 1.0 + norm(b)^2))
    end,
    Check("Rotation about a circle"; tolerance = 1e-9, when = is_3d) do rng, t
        c, u, r, angle = random_point(rng, 3), random_unit(rng, 3), 0.5 + rand(rng), 2.0 * rand(rng)
        f = G.circular_rotation(t.model, c, r, u, angle)
        ring = subspace(euclidean_base(t), nullspace(reshape(u, 1, 3)))
        x = round_point(rng, c, ring, r^2)
        whole = G.circular_rotation(t.model, c, r, u, 2pi / 3)
        # The points of the circle are fixed, and three thirds of a turn are the identity.
        (relative_error(moved_point(t, f, x), x, 10.0), motion_error(rng, t, whole * whole * whole, x -> x), isometry_error(big_array(metric_matrix(base_space(f))), Matrix(f)))
    end,
    Check("Images of rounds"; tolerance = 1e-9) do rng, t
        n, g = dimensions(t), t.model
        c, k, r2, h, a, s = random_point(rng, n), rand(rng, 1:n), 0.5 + rand(rng), random_rotation(rng, n), random_point(rng, n), 0.5 + rand(rng)
        e = random_attitude(rng, t, k)
        f = G.translation(g, a) * G.euclidean_rotation(g, h) * G.scaling(g, s)
        d = G.decode_opns_round(g, f(G.opns_round(g, c, e, r2)))
        (relative_error(G.center(d), s * h * c + a, 10.0), relative_error(G.squared_radius(d), s^2 * r2, 10.0), span_error(h * basis_matrix(e), basis_matrix(G.get_vga_attitude(d))))
    end,
    Check("Conversions between shapes"; tolerance = 1e-9) do rng, t
        n, g = dimensions(t), t.model
        c, r2 = random_point(rng, n), 0.5 + rand(rng)
        a = random_attitude(rng, t, rand(rng, 1:n))
        s, f = G.opns_round(g, c, a, r2), G.opns_flat(g, c, a)
        (G.is_same_opns_flat(g, G.opns_round_to_flat(g, s), f), G.is_same_opns_direction(g, G.opns_flat_to_direction(g, f), G.opns_direction(g, a)),
         G.is_same_opns_tangent(g, G.opns_round_to_tangent(g, s), G.opns_tangent(g, c, a)), blade_error(G.normalize_opns_round(g, 3.0 * s), exterior(s)))
    end,
    Check("The reflection that exchanges the null vectors"; tolerance = 1e-13) do rng, t
        f, o, i = G.musical_isomorphism(t.model), to_vector(G.eo(t.model)), to_vector(G.ei(t.model))
        (relative_error(f(o), -i), relative_error(f(i), -o), relative_error(G.musical_isomorphism_matrix(t.model), Matrix(f)))
    end,
]
# The transversion is the translation by ±v between two inversions in the unit sphere.
function transversion_error(t, v)
    g = t.model
    inversion = G.spherical_inversion(g, zeros(dimensions(g)), 1.0)
    f = Matrix(G.transversion(g, v))
    return minimum(relative_error(Matrix(inversion * G.translation(g, x) * inversion), f) for x in (v, -v, v / 2, -v / 2))
end

"""The checks of affine subspaces, part of the suites of both models."""
const AFFINE_CHECKS = [
    Check("Affine subspaces"; tolerance = 1e-10) do rng, t
        n = dimensions(t)
        k = rand(rng, 1:n-1)
        c, x, a, h = random_point(rng, n), random_point(rng, n), random_attitude(rng, t, k), random_rotation(rng, n)
        q = basis_matrix(a)
        s = AffineSubspace(c, a)
        y = c + q * (q' * (x - c))
        moved = G.transform(s, h, x)
        (relative_error(G.project(s, x), y, 1.0), relative_error(distance(s, x), norm(x - y), 1.0), y in s, distance(s, x) < 1e-3 || !(x in s),
         relative_error(G.project(G.translate(s, x), c + x), c + x, 1.0), relative_error(distance(moved, h * c + x), 0.0, 1.0), span_error(h * q, basis_matrix(G.linear_subspace_base(moved))))
    end,
    Check("Intersection and join of affine subspaces"; tolerance = 1e-8) do rng, t
        n, e = dimensions(t), euclidean_base(t)
        c, q = random_point(rng, n), random_orthogonal(rng, n)
        i, j = minmax(rand(rng, 1:n), rand(rng, 1:n))
        a, b = AffineSubspace(c, subspace(e, q[:, 1:j])), AffineSubspace(c + q[:, 1:i] * random_coordinates(rng, i), subspace(e, q[:, [1:i-1; n]]))
        common = intersect(a, b)
        common === nothing && return false
        (distance(a, G.origin(common)), distance(b, G.origin(common)), grade(G.linear_subspace_base(common)) == (j == n ? i : i - 1),
         distance(join(a, b), G.origin(a)), distance(join(a, b), G.origin(b)))
    end,
]
