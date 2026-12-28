# The results that NuGA.jl, NuGApy and the C# library NuGA.NET must share, up to 1e-10.

using NuGA.Geometry
using NuGA.Algebra: Algebra, GeometricAlgebra, Multivector, QuadraticForm, blade_term, euclidean, multivector, scalar_part, vector, vectors
using NuGA.LinAlg: LinAlg, DualQuaternion, Quaternion, from_axis_angle, from_yaw_pitch_roll, motion, screw, sclerp, then
using NuGA.Symmetry
using NuGA.Outermorphisms, NuGA.Forms, NuGA.Estimation, NuGA.Filtering
using NuGA.Calculus

const REFERENCE = TOML.parsefile(joinpath(@__DIR__, "fixtures", "csharp.toml"))
rows_of(x) = permutedims(reduce(hcat, [Float64.(r) for r in x]))

# A result as rows of real numbers
as_rows(x::Number) = fill(Float64(x), 1, 1)
as_rows(x::AbstractVector{<:Real}) = permutedims(Float64.(x))
as_rows(x::AbstractMatrix{<:Real}) = Float64.(x)
as_rows(x::AbstractVecOrMat{<:Complex}) = [as_rows(real(x)); as_rows(imag(x))]
as_rows(q::Quaternion) = as_rows(Vector(q))
as_rows(q::DualQuaternion) = [as_rows(q.real); as_rows(q.dual)]

function compare(name, compute, tolerance = 1e-10)
    case = REFERENCE[name]
    inputs = Dict(k => rows_of(v) for (k, v) in case["inputs"])
    results = compute(inputs)
    outputs = case["outputs"]
    @testset "$name $key" for key in sort!(collect(keys(outputs)))
        expected, actual = rows_of(outputs[key]), as_rows(results[key])
        @test size(actual) == size(expected) && maximum(abs, actual - expected) <= tolerance * max(1.0, maximum(abs, expected))
    end
    @test keys(results) == keys(outputs)
end

function make_space(family, signature, metric)
    p, q, r = Int.(signature)
    family == "euclidean" && return EuclideanQuadraticSpace(p)
    family == "witt" && return WittQuadraticSpace(p, q)
    family == "sylvester" && return SylvesterQuadraticSpace(metric)
    return from_signature(p, q, r)
end

orthogonal_projector(a) = basis_matrix(a) * basis_matrix(a)'

function space_results(family, c)
    s = make_space(family, c["signature"], c["metric"])
    @test signature(s) == Tuple(Int.(vec(c["signature"])))
    x, frame = vec(c["x"]), c["frame"]
    plane, b = subspace(s, c["a"], 1.5), bivector(s, c["c"])
    isometry, f = exp_as_matrix(b), similitude_from_bivector(s, b, 2.0)
    return Dict("projection" => project_vector(plane, x), "plane_magnitude_squared" => magnitude_squared(plane), "plane_matrix" => get_bivector_matrix(plane),
        "outer_projector" => orthogonal_projector(plane ∧ subspace(s, c["b"])), "complement_projector" => orthogonal_projector(complement(plane)),
        "exp" => isometry, "similarity" => Matrix(f), "log" => coefficients_matrix(log(f)),
        "frame_image" => get_optimal_frame_isometry_matrix(s, frame, isometry * frame) * frame)
end

function round_results(c)
    g = CanonicalCGaGeometricSpace(3)
    blade = opns_round(g, vec(c["center"]), subspace(EuclideanQuadraticSpace(3), c["directions"]), 1.3, 2.0)
    d = decode_opns_round(g, blade)
    return Dict("center" => center(d), "squared_radius" => squared_radius(d), "magnitude_squared" => magnitude_squared(blade),
        "attitude" => get_bivector_matrix(decode_opns_blade_cga_attitude(g, blade)), "point" => to_vector(point(g, vec(c["point"]))))
end

function multivector_results(c)
    ga = GeometricAlgebra(c["metric"])
    a, b = multivector(ga, vec(c["a"])), multivector(ga, vec(c["b"]))
    return Dict(string(f) => Algebra.to_array(f(a, b)) for f in (Algebra.gp, Algebra.op, Algebra.lcp, Algebra.rcp, Algebra.fdp, Algebra.hip, Algebra.cp, Algebra.acp))
end

function quaternion_results(c)
    q, q2, v = from_axis_angle(Quaternion, vec(c["axis"]), 1.1), from_axis_angle(Quaternion, vec(c["axis2"]), 2.3), vec(c["v"])
    return Dict("q" => q, "product" => q * q2, "rotated" => q(v), "first_then_second" => then(q, q2)(v), "slerp" => slerp(q, q2, 0.3),
        "yaw_pitch_roll" => from_yaw_pitch_roll(Quaternion, 0.3, -0.5, 1.1))
end

function dual_quaternion_results(c)
    axis, axis2, v, t1, t2 = (vec(c[k]) for k in ("axis", "axis2", "v", "t1", "t2"))
    m, m2 = motion(t1, from_axis_angle(Quaternion, axis, 1.1)), motion(t2, from_axis_angle(Quaternion, axis2, 2.3))
    return Dict("motion" => m, "product" => m * m2, "log" => log(m), "power" => m^0.4, "inverse" => inv(m), "sclerp" => sclerp(m, m2, 0.3),
        "point" => LinAlg.transform_points(m, v), "vector" => LinAlg.transform_vectors(m, v), "line" => LinAlg.transform_line(m, LinAlg.dual_line(v, cross(v, t1))),
        "plane" => LinAlg.transform_plane(m, LinAlg.dual_plane(axis, 0.7)), "screw" => screw(axis, 1.1, 0.5, t1))
end

function symmetry_results(c)
    u, z = (complex.(c[k][1, :], c[k][2, :]) for k in ("u", "z"))
    x, a, n = c["samples"], c["a"], length(u)
    split = polarization(u)
    kernel, signal = permutedims(c["kernel"]), permutedims(c["x"])    # one row for each time here
    dimensions_of = (cyclic_phase_shift(n), dihedral_phase_shift(n), cyclic_phase_shift_with_quarter_turn(n), quarter_turn(n))
    return Dict("sequences" => analyze(SequenceTransform(n), u), "clarke" => analyze(ClarkeTransform(n), u),
        "plus" => phasor(split.plus), "minus" => phasor(split.minus), "cyclic" => average(cyclic_phase_shift(n), a), "dihedral" => average(dihedral_phase_shift(n), a),
        "dihedral_quarter_turn" => average(dihedral_phase_shift_with_quarter_turn(n), a), "torus" => average(tops_torus(n), a), "rotations" => average(special_orthogonal(2n), a),
        "dimensions" => [commutant_dimension(g) for g in dimensions_of], "joint_dft" => joint_dft(x), "analytic" => analytic_signal(x), "hilbert" => hilbert(x),
        "rotating_frame" => rotating_frame_from_dq_gains(length(z), 2, 1.5, -0.5)(z), "steered" => permutedims(SteeredConvolution(kernel, minimal_rotor)(signal)),
        "steered_algebra" => permutedims(SteeredConvolution(kernel, left_multiplication)(signal)))
end

# ---------------------------------------------------------------------------------------------- outermorphisms

skew_or_projector(a) = (q = basis_matrix(a); weight(a) * (q[:, 1] * q[:, 2]' - q[:, 2] * q[:, 1]'))

function map_results(c)
    s, e = from_signature(3, 1, 0), EuclideanQuadraticSpace(3)
    f = Outermorphism(s, e, c["a"])
    return Dict("vector" => f(vec(c["x"])), "blade" => skew_or_projector(f(subspace(s, c["plane"], 1.5))), "bivector" => coefficients_matrix(f(bivector(s, c["c"]))),
        "adjoint" => Matrix(f'), "compound" => compound_matrix(f, 2), "kernel" => orthogonal_projector(kernel(f)),
        "pull_back" => orthogonal_projector(pull_back(f, subspace(e, c["target"]))))
end

function operator_results(c)
    s, x = from_signature(3, 1, 0), vec(c["x"])
    f, blade = Outermorphism(s, c["a"]), subspace(s, c["plane"])
    similitude = similitude_from_bivector(s, bivector(s, c["c"]), 2.0)
    return Dict("determinant" => det(f), "inverse" => Matrix(inv(f)), "power" => Matrix(f^3), "normal" => map_hyperplane_normal(f, x),
        "dual_blade" => skew_or_projector(map_dual_subspace(f, blade)), "hyperplane_reflection" => Matrix(hyperplane_reflection(s, x)),
        "projection" => Matrix(subspace_projection(blade)), "rejection" => Matrix(subspace_rejection(blade)), "reflection" => Matrix(subspace_reflection(blade)),
        "similitude" => Matrix(from_similitude(Outermorphism, similitude)), "coordinates" => Matrix(change_of_coordinates(s, WittQuadraticSpace(3, 1))))
end

function projective_results(c)
    p, x = PGaGeometricSpace(3), vec(c["x"])
    camera = pinhole_camera(p, c["calibration"], nothing, vec(c["translation"]))
    # The image line n·x + δ = 0 as the vector n + δ e₀
    line = map_flat(camera, Geometry.line(p, x, vec(c["d"])))
    l = vec(basis_matrix(line))
    l *= sign(l[1]) / norm(l[1:2])
    return Dict("homography" => map_points(homography(p, c["h"]), x), "image" => camera(x), "depth" => depths(camera, x), "center" => center(camera),
        "line_normal" => l[1:2], "line_distance" => l[3], "clarke" => Matrix(plane_outermorphism(ClarkeTransform(6), 1)))
end

function camera_filter_results(c)
    p = PGaGeometricSpace(3)
    s = MotorStates(p)
    camera = pinhole_camera(p, c["calibration"], nothing, [0, 0, 7])
    x, d, points, starts, ends = (permutedims(c[k]) for k in ("x", "d", "points", "starts", "ends"))
    results = Dict{String,Any}()
    first_residual(m, k) = NuGA.Filtering.linearize(m, s, estimate(k).mean)[1]
    for (name, loss) in ("normal" => nothing, "huber" => HuberLoss(), "student" => StudentTLoss(3))
        k = KalmanFilter(Gaussian(s, identity_similitude(galilean_space_base(p)), 0.1 * Matrix(1.0I, 6, 6)); loss)
        m = MotorMeasurements(k)
        lines, seen = measured_camera_lines(m, camera, x, d, starts, ends, 0.36), measured_camera_points(m, camera, x, points, 0.36)
        if loss === nothing
            results["points_residual"], results["lines_residual"] = first_residual(seen, k), abs.(first_residual(lines, k))
        end
        update!(k, lines)
        update!(k, seen)
        motion = Geometry.decode_motion(p, estimate(k).mean)
        results["$(name)_rotation"], results["$(name)_translation"] = motion.rotation, motion.translation
        results["$(name)_covariance"] = covariance_matrix(estimate(k).covariance)
    end
    return results
end

const KINDS = [:zero, :injective, :surjective, :invertible, :automorphism, :orientation_preserving, :similarity, :isometry, :similitude, :rotation, :scaling,
    :identity, :projection, :orthogonal_projection, :involution, :self_adjoint, :skew_adjoint, :normal]
kind_number(f) = sum(1 << (i - 1) for i in indexin(classify(f), KINDS); init = 0)

function function_results(c)
    x, y, e = SylvesterQuadraticSpace(c["metric_in"]), SylvesterQuadraticSpace(c["metric_out"]), EuclideanQuadraticSpace(4)
    f, g, h = Outermorphism(x, y, c["a"]), Outermorphism(e, x, c["square"]), Outermorphism(e, c["square"])
    d, polar, blade = svd(f), polar_decomposition(g), subspace(x, c["plane"])
    restriction = Matrix(restrict(f, blade))
    turn = exp(from_bivector(OuterDerivation, skew_bivector(h)))
    maps = (f, h, turn, subspace_projection(blade), hyperplane_reflection(e, c["a"][1, :]), scaling_outermorphism(e, -2))
    return Dict("singular_values" => d.singular_values, "principal_plane" => orthogonal_projector(input_subspace(d, 2)), "largest_gain" => largest_gain(d, 2),
        "isometry" => Matrix(polar.isometry), "stretch" => Matrix(polar.stretch), "output_stretch" => Matrix(output_stretch(polar)),
        "pseudoinverse" => Matrix(pinv(f)), "low_rank" => Matrix(low_rank_approximation(f, 2)), "condition_number" => cond(g),
        "volume_factor" => volume_factor(f, blade), "restriction" => restriction * restriction', "adjugate" => Matrix(adjugate(h)),
        "characteristic" => characteristic_coefficients(h), "trace" => tr(h), "symmetric" => Matrix(symmetric_part(h)),
        "nearest_similitude" => Matrix(nearest_similitude(h)), "log_determinant" => sign_and_log_determinant(h)[2],
        "kinds" => Float64[kind_number(m) for m in maps])
end

function generator_results(c)
    s = from_signature(3, 1, 0)
    d, e = OuterDerivation(s, c["a"]), OuterDerivation(s, c["b"])
    f = exp(d)
    polar = polar_decomposition(f)
    return Dict("exponential" => Matrix(f), "long_exponential" => Matrix(exp(d, 9)), "logarithm" => Matrix(log(f)), "fractional_power" => Matrix(f^0.3),
        "interpolation" => Matrix(interpolate(f, exp(e), 0.25)), "commutator" => Matrix(commutator(d, e)), "compound" => compound_matrix(d, 2),
        "symmetric" => Matrix(symmetric_part(d)), "skew" => coefficients_matrix(skew_bivector(d)),
        "flow" => Matrix(exp(from_bivector(OuterDerivation, skew_bivector(d)))), "bivector" => coefficients_matrix(d(bivector(s, c["c"]))),
        "isometry" => Matrix(polar.isometry), "stretch" => Matrix(polar.stretch))
end

function fit_results(c)
    p, plane, e = PGaGeometricSpace(3), PGaGeometricSpace(2), EuclideanQuadraticSpace(3)
    x, seen, wrong, affine = (permutedims(c[k]) for k in ("x", "image", "wrong", "affine"))
    pairs(a, b) = collect(zip(eachrow(c[a]), eachrow(c[b])))
    fits = Dict("camera" => fit_projective_map(p, plane; points = x => seen),
        "lines" => fit_projective_map(p, plane; points = x => seen, lines = pairs("starts", "ends") => pairs("first", "last")),
        "huber" => fit_projective_map(p, plane; points = x => wrong, loss = HuberLoss()),
        "student" => fit_projective_map(p, plane; points = x => wrong, loss = StudentTLoss(3)),
        "affine" => fit_projective_map(p; points = x => affine, is_affine = true), "vectors" => fit_outermorphism(e, x, affine))
    results = Dict{String,Any}()
    for (name, r) in fits
        a = map_matrix(r.map)
        results["$(name)_matrix"], results["$(name)_sigma"] = a / (norm(a) * sign(a[end, end])), r.standard_deviation
        results["$(name)_weights"], results["$(name)_residuals"] = r.weights, permutedims(r.residuals)
    end
    k = camera_parameters(fits["camera"].map)
    results["camera_covariance"] = point_covariance(fits["camera"], [0.3, 0.2, -0.1])
    results["calibration"], results["rotation"], results["translation"] = k.calibration, k.rotation, k.translation
    return results
end

function operation_results(c)
    x, y, s = SylvesterQuadraticSpace(c["metric_in"]), SylvesterQuadraticSpace(c["metric_out"]), from_signature(3, 1, 0)
    f, g = Outermorphism(x, y, c["a"]), Outermorphism(s, c["square"])
    d, e, h = (OuterDerivation(s, c[k]) for k in ("p", "q", "c"))
    turn(d) = exp(from_bivector(OuterDerivation, skew_bivector(d)))
    generator(t) = d + sin(3t) * e + t^2 * h
    weights, times = vec(c["weights"]), vec(c["times"])
    moving = boost_and_rotation(turn(d), vec(c["observer"]))
    shift = Outermorphism(s, [Float64(mod(i, 4) + 1 == j) for i in 1:4, j in 1:4])
    return Dict("solution" => g \ c["y"][1:4, :], "least_squares" => solve_least_squares(f, c["y"]), "smallest_gain" => smallest_gain(svd(f), 2),
        "condition" => condition_number(f, 2), "distance" => distance_to_isometry(f), "volume_preserving" => Matrix(volume_preserving_part(g)),
        "conjugate" => Matrix(conjugate_by(exp(d), g)), "order" => get_order(conjugate_by(shift, g)),
        "mean" => Matrix(mean_map([exp(d), exp(e), exp(h)]; weights)),
        "mean_similitude" => Matrix(mean_map([turn(d), scaling_outermorphism(s, 2) * turn(e), turn(h)]; weights)),
        "boost" => Matrix(moving.boost), "rotation" => Matrix(moving.rotation), "rapidity" => moving.rapidity, "velocity" => moving.velocity,
        "boost_bivector" => coefficients_matrix(moving.bivector), "magnus" => Matrix(magnus_exp(generator, 0.2, 1.5, 3)),
        "magnus_samples" => Matrix(magnus_exp(times, generator.(times))))
end

function coning_results(c)
    s = ExtendedPoseStates()
    r, t = decode_pose(s, change_versor(s, vec(c["change"])))
    f = InertialFilter(r, t[:, 1], t[:, 2], repeat([0.01, 0.04, 0.09]; inner = 3); biases = fill(0.01, 6), bias_covariance = 1e-3, coning_correction = true)
    for k in 1:4
        predict_inertial!(f, c["w"][k, :], c["a"][k, :], k == 2 ? 0.2 : 0.1, 1e-3)
    end
    p = pose_parts(f)
    return Dict("rotation" => p.rotation, "velocity" => p.velocity, "position" => p.position, "covariance" => covariance_matrix(estimate(f).covariance))
end

function subspace_covariance_results(c)
    x, y = SylvesterQuadraticSpace(c["metric_in"]), SylvesterQuadraticSpace(c["metric_out"])
    fit, blade = fit_outermorphism(x, permutedims(c["source"]), permutedims(c["target"]), y), subspace(x, c["plane"])
    others = [subspace(y, c["others"][:, 2k-1:2k]) for k in 1:3]
    exact, uncertain = subspace_covariance(fit, blade), subspace_covariance(fit, blade, 1e-4)
    return Dict("image" => orthogonal_projector(exact.mean), "exact" => [distance(exact, b) for b in others], "uncertain" => [distance(uncertain, b) for b in others])
end

function form_results(c)
    s = SylvesterQuadraticSpace(c["metric"])
    b, stiffness, mass = (BilinearForm(s, c[k]) for k in ("matrix", "stiffness", "mass"))
    x, y, a, u, symmetric = vec(c["x"]), vec(c["y"]), c["a"], subspace(s, c["u"]), symmetric_part(b)
    axes, modes = principal_axes(symmetric), principal_axes(stiffness, mass)
    degenerate = BilinearForm(s, a * Diagonal([1, -2, 0]) * a')
    return Dict("value" => b(x, y), "quadratic" => evaluate_quadratic(b, x), "many" => evaluate_many(b, c["u"], c["v"]),
        "blades" => evaluate_blades(b, u, subspace(s, c["v"], 2.0)), "compound" => compound_matrix(b, 2),
        "pull_back" => Matrix(pull_back(Outermorphism(EuclideanQuadraticSpace(3), s, a), b)), "operator" => Matrix(to_operator(b)),
        "bivector" => coefficients_matrix(to_bivector(b)), "from_bivector" => Matrix(from_bivector(BilinearForm, bivector(s, c["c"]))),
        "signatures" => Float64[signature(symmetric)..., signature(degenerate)..., rank(degenerate)], "radical" => orthogonal_projector(radical(degenerate)),
        "complement" => orthogonal_projector(orthogonal_complement(b, u)), "principal_values" => axes.values,
        "principal_plane" => orthogonal_projector(axes_subspace(axes, 2:3)), "modes" => modes.values,
        "softest_mode" => orthogonal_projector(axes_subspace(modes, 1)), "nearest_positive" => Matrix(nearest_positive(b)),
        "limited" => Matrix(nearest_positive(b, 0.3, mass)))
end

function integration_results(c)
    ga, space, r = GeometricAlgebra(QuadraticForm([-1 0 0; 0 1 0; 0 0 1])), euclidean(GeometricAlgebra, 3), Dict{String,Any}()
    dense(x::Multivector) = [x[[i for i in 1:3 if (mask >> (i - 1)) & 1 == 1]] for mask in 0:7]
    dense(a::AlternatingForm) = dense(a.components)
    constant = foldl(+, (blade_term(ga, [i for i in 1:3 if (mask >> (i - 1)) & 1 == 1], v) for (mask, v) in zip(0:7, c["c"])))
    x, y, apex, columns = vector(ga, vec(c["x"])), vector(ga, vec(c["y"])), vector(ga, vec(c["corner"])), vectors(ga, c["frame"])
    field(p) = p * constant * p + constant * sin(p[1])
    bend(u...) = foldl(+, (columns[i] * (t + 0.3 * sin(t * u[mod1(i + 1, length(u))])) for (i, t) in enumerate(u)); init = apex)
    patch(m, simplex = false) = parametrized_domain(bend, fill((0, 1), m); simplex)
    r["curl_curl"] = dense(curl(p -> curl(field, p), x))
    r["square"] = dense(vector_derivative(p -> vector_derivative(field, p), x))
    r["divergence_gradient"] = scalar_part(divergence(p -> gradient(q -> scalar_part(q * q) * cos(q[2]), p), x))
    for k in 0:3
        w = DifferentialForm(ga, k, p -> grade(field(p), k))
        r["hodge_$k"], r["laplacian_$k"] = dense(hodge_dual(w)(x)), dense(laplacian(w)(x))
        plane = GeometricAlgebra(QuadraticForm([-1 0; 0 1]))
        r["pull_back_$k"] = k > 2 ? 0.0 : [(z = pull_back(q -> bend(q[1], q[2]), plane, w)(vector(plane, vec(c["y"]))).components;
            [z[Int[]], z[1], z[2], z[1, 2]]); zeros(4)]
        if k > 0
            r["codifferential_$k"] = dense(codifferential(w)(x))
            r["integral_$k"], r["simplex_$k"] = integrate(w, patch(k); order = 6), integrate(w, patch(k, true); order = 6)
            r["flat_$k"] = integrate(w, simplex_domain([apex; columns[1:k]]); order = 6)
        end
        k == 3 && continue
        d = exterior_derivative(w)
        r["derivative_$k"], r["boundary_$k"] = dense(d(x)), integrate(w, boundary(patch(k + 1)); order = 6)
        r["potential_$k"] = dense(potential(d, apex; order = 8)(x))
    end
    mesh = mesh_domain(space, permutedims(c["points"]), [(1, 2, 3), (1, 3, 4), (1, 4, 2), (2, 5, 3), (3, 5, 4), (4, 5, 2)])
    direction = vec(c["density"])
    solid, shell = moments(cone(mesh, vector(space, vec(c["x"]))); signed = true), moments(mesh)
    weighted = moments(mesh, p -> 1 + dot(to_vector(p, 3), direction)^2; order = 4)
    r["shell_mass"], r["shell_centroid"], r["shell_second"] = shell.mass, dense(shell.centroid), shell.second_moment
    r["solid_mass"], r["solid_centroid"] = solid.mass, dense(solid.centroid)
    r["solid_inertia"] = Matrix(inertia_form(EuclideanQuadraticSpace(3), solid, vector(space, direction)))
    r["weighted_mass"], r["weighted_second"] = weighted.mass, weighted.second_moment
    r["measure"], r["directed_measure"] = measure(patch(2); order = 6), dense(directed_measure(patch(2); order = 6))
    r["adaptive"] = integrate_adaptive(p -> sqrt(abs(p[1] - apex[1])), patch(1)).value
    return r
end

@testset "Results of NuGA.NET" begin
    for family in ("canonical", "euclidean", "witt", "degenerate", "sylvester")
        compare("space-$family", c -> space_results(family, c))
    end
    compare("conformal-round", round_results)
    compare("multivectors-canonical", multivector_results)
    compare("multivectors-dense", multivector_results)
    compare("quaternions", quaternion_results)
    compare("dual-quaternions", dual_quaternion_results)
    compare("symmetry", symmetry_results)
    compare("outermorphism-map", map_results)
    compare("outermorphism-operator", operator_results)
    compare("outermorphism-projective", projective_results)
    compare("outermorphism-cameras", camera_filter_results)
    compare("outermorphism-functions", function_results)
    compare("outermorphism-generators", generator_results)
    compare("outermorphism-fits", fit_results, 1e-7)    # the iterations stop far below the noise, but above the rounding errors
    compare("outermorphism-operations", operation_results)
    compare("filter-coning", coning_results)
    compare("outermorphism-covariance", subspace_covariance_results, 1e-8)
    compare("bilinear-form", form_results)
    compare("integration-and-forms", integration_results)
end
