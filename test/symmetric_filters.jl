# Modes of groups, causal passivity and margins, and the filters for symmetric systems and polyphase signals against NuGApy.
using NuGA.Filtering, NuGA.Geometry, NuGA.Symmetry
using NuGA.Symmetry: discretized

group_of(c) = FiniteMatrixGroup("G", as_matrix.(c["generators"]))
kinds(modes) = [[Int(m.type), irrep_dimension(m), multiplicity(m)] for m in modes]
parts(a) = (real(a), imag(a))
finite(x) = isfinite(x) ? x : copysign(1e99, x)
rows(a::AbstractArray{<:Any,3}) = [a[i, :, :] for i in axes(a, 1)]
summary_of(g::Gaussian) = (g.mean, covariance_matrix(g.covariance))
cases = Dict{String,Function}()

cases["modes"] = function (c)
    g, a = group_of(c), as_matrix(c["a"])
    m = ModeDecomposition(g)
    check(c, "kinds", kinds(m), 0)
    check(c, "dimension", dimension(m), 0)
    check(c, "projectors", projector.(m.modes), 1e-10)
    check(c, "nearest", mode_operator(m, blocks(m, a)), 1e-10)
    check(c, "average", average(g, a), 1e-12)
    check(c, "defect", defect(m, a), 1e-10)
    check(c, "traces", [parts(tr(block(x, a))) for x in m], 1e-10)
    check(c, "subspaces", [size(b, 2) for b in invariant_subspaces(g)], 0)
    check(c, "average_covariance", covariance_matrix(average_covariance(a * a', g)), 1e-12)
    for x in m
        b, z = block(x, a), mode_coordinates(x, a[:, 1])
        @test block_of(x, coefficients(x, a)) ≈ b
        @test block(x, mode_operator(x, b)) ≈ b
        @test mode_vector(x, z) ≈ projector(x) * a[:, 1]
        @test size(b) == (block_size(x), block_size(x))
    end
end
cases["named"] = function (c)
    named = Dict("permutations4" => () -> phase_permutations(4), "dual" => dual_three_phase, "dual_reciprocal" => () -> dual_three_phase(true),
        "circle" => () -> quarter_turn(2))
    g, a = named[c["group"]](), as_matrix(c["a"])
    m = ModeDecomposition(g)
    check(c, "kinds", kinds(m), 0)
    check(c, "average", average(g, a), 1e-12)
    check(c, "nearest", mode_operator(m, blocks(m, a)), 1e-10)
    check(c, "projectors", projector.(m.modes), 1e-10)
end
cases["conjugation"] = c -> check(c, "parts", [[[Int(x.type), x.irrep_dimension, x.multiplicity] for x in cyclic_with_quarter_turn_and_conjugation_decomposition(n)] for n in 3:6], 0)
cases["filter"] = function (c)
    g = group_of(c)
    f, q, r, h, p, z = (as_matrix(c[k]) for k in ("f", "q", "r", "h", "p", "z"))
    n = dimension(g)
    k = SymmetricKalmanFilter(g, as_floats(c["mean"]), c["lost"] ? unknown_covariance(n) : p)
    results = map(1:4) do i
        i > 1 && predict!(k, f, q; offset = as_floats(c["offset"]))
        u = update!(k, z[i, :], h, r; gate = i == 3 ? 0.5 : nothing)
        (u.innovation, normalized_innovation_squared(u), degrees_of_freedom(u), u.log_likelihood, u.is_accepted)
    end
    check(c, "results", results, 1e-9)
    check(c, "mean", k.mean, 1e-10)
    check(c, "covariance", covariance_matrix(k.covariance), 1e-10)
    check(c, "log_likelihood", k.log_likelihood, 1e-10)
    check(c, "smooth", summary_of.(smooth(k)), 1e-9)
    s = symmetric_steady_state(g, f, q, h, r)
    check(c, "steady", (covariance_matrix(s.prediction), covariance_matrix(s.estimate), s.gain, s.closed_loop, s.is_stable), 1e-9)
    check_result(() -> predict!(k, f, Matrix(Diagonal(1.0:n))), c, "bad_noise", 0)
    check_result(() -> predict!(k, triu(ones(n, n)), q), c, "bad_matrix", 0)
    check(c, "filters", length(small_filters(k)), 0)
end
cases["covariances"] = function (c)
    shift, swap = as_matrix.(c["generators"])
    g, wide = FiniteMatrixGroup("shift", [shift]), FiniteMatrixGroup("dihedral", [shift, swap])
    x, f, h, q, r, six = (as_matrix(c[k]) for k in ("x", "f", "h", "q", "r", "six"))
    test(t) = (t.statistic, t.degrees_of_freedom, t.p_value)
    check(c, "shares", symmetry_shares(q, [g, wide]), 1e-12)
    check(c, "circularity", circularity_coefficients(six), 1e-10)
    check(c, "estimate", covariance_matrix(estimate_symmetric_covariance(x, g)), 1e-12)
    check(c, "test", test(symmetry_test(x, g)), 1e-10)
    check(c, "test_mean", test(symmetry_test(x, wide; mean = zeros(3))), 1e-10)
    report = averaged_filter_report(g, g, f, q, h, r)
    check(c, "report", (covariance_matrix(report.actual), covariance_matrix(report.averaged.prediction), covariance_matrix(report.optimal.prediction),
        total_variance(report), loss(report)), 1e-10)
    check_result(() -> symmetry_test(x[1:3, :], g), c, "few", 0)
    @test 0.0 < symmetry_test(x, g; simulations = 200).p_value <= 1.0
end
function tracked(components, samples, lost, frequency = 50.0; options...)
    k = PolyphaseTracker(2000.0, frequency, components; noise = 4e-4, amplitude_noise = 0.01, options...)
    y = copy(samples)
    for (i, p) in lost
        y[i+1, p+1] = NaN
    end
    first_part = [normalized_innovation_squared(update!(k, collect(z))) for z in eachrow(y)]
    e = estimate(k)
    ph, q = phase_phasors(e)
    return ((first_part, e.time, parts(phasors(e)), parts(synchronous_phasors(e)), amplitudes(e), amplitude_deviations(e), tone_frequencies(e),
                frequency_deviations(e), phase_values(e), parts(ph), covariance_matrix(q), k.log_likelihood),
        [(s.mean, covariance_matrix(s.covariance)) for s in smooth(k)][1:8:end])
end
cases["tracker"] = function (c)
    x = as_matrix(c["x"])
    harmonics, wide = ([(s, Float64(m), t + 1) for (s, m, t) in c[key]] for key in ("components", "wide"))
    check(c, "known", tracked(nothing, x, []), 1e-8)
    check(c, "missing", tracked(harmonics, x, c["gone"]), 1e-8)
    check(c, "unknown", tracked(harmonics, x[1:20, :], [(7, 1)], 51.0; frequency_deviation = 2.0, frequency_noise = 0.1), 1e-6)
    check(c, "start", tracked(nothing, x[1:10, :], []; start = ([complex(z...) for z in c["start"]], 0.1)), 1e-9)
    k = PolyphaseTracker(2000.0, 50.0, wide; noise = 4e-4, amplitude_noise = 0.01, phases = 5)
    y = as_matrix(c["x5"])
    y[31, 3] = NaN
    @test k.filter isa SymmetricKalmanFilter
    for z in eachrow(y)
        update!(k, collect(z))
    end
    e = estimate(k)
    check(c, "modes", (e.mean, deviations(e.covariance), k.log_likelihood, smooth(k)[4].mean), 1e-8)
end
cases["markers"] = function (c)
    model = c["model"] == "pga" ? PGaGeometricSpace(c["n"]) : CanonicalCGaGeometricSpace(c["n"])
    markers, p = as_vectors(c["markers"]), as_matrix(c["p"])
    y = PoseSymmetry(MotorStates(model, Symbol(c["group"])), markers, c["kinds"])
    check(c, "count", length(y.rotations), 0)
    check(c, "center", y.center, 1e-13)
    check(c, "to_center", y.to_center, 1e-13)
    check(c, "pattern", y.pattern, 0)
    check(c, "defect", defect(y, p), 1e-10)
    check(c, "average", covariance_matrix(average(y, p)), 1e-10)
    check(c, "kinds", sort(kinds(y.modes)), 0)
    middle = sum(markers) / length(markers)
    check(c, "sum", sum(marker_symmetries([m - middle for m in markers], c["kinds"])), 1e-10)
end
cases["frame"] = function (c)
    f, q, r, h, z, p = (as_matrix(c[k]) for k in ("f", "q", "r", "h", "z", "p"))
    function turning(uses_steady_gain, misses)
        k = RotatingFrameFilter(as_floats(c["mean"]), p, f, q, h, r, frame_rotation(0.3), frame_rotation(0.3); uses_steady_gain)
        list = map(1:6) do i
            predict!(k; offset = as_floats(c["c"]))
            y = z[i, :]
            misses && i == 4 && (y[1] = NaN)
            u = update!(k, y)
            (u.innovation, u.log_likelihood)
        end
        result = (list, k.log_likelihood, summary_of(estimate(k)), summary_of(frame_estimate(k)), frame(k))
        return uses_steady_gain ? result : (result, summary_of.(smooth(k)))
    end
    check(c, "optimal", turning(false, true), 1e-10)
    check(c, "steady", turning(true, false), 1e-10)
    check(c, "mirror", mirror_parts(p), 1e-13)
end
cases["spectra"] = function (c)
    g = group_of(c)
    f, h, q, r = (as_matrix(c[k]) for k in ("f", "h", "q", "r"))
    s = state_space_spectrum(f, q, c["period"], h)
    w = wiener_filter(s, stack(fill(complex(r), c["period"]); dims = 1))
    check(c, "spectrum", (rows(real(s)), rows(imag(s))), 1e-11)
    check(c, "kernel", rows(w.operator.taps), 1e-10)
    check(c, "error", (rows(real(w.error_spectrum)), rows(imag(w.error_spectrum))), 1e-10)
    check(c, "error_covariance", error_covariance(w), 1e-10)
    response = SteadyResponse(FilterStep(f, q, h, r))
    for (key, from) in (("filter", filter_response), ("prediction", prediction_response), ("smoother", smoother_response))
        a = [from(response, angle) for angle in c["angles"]]
        check(c, key, (real.(a), imag.(a)), 1e-10)
    end
    modes = ModeDecomposition(g)
    traces = [tr.(mode_blocks(response, filter_response(response, a), modes)) for a in c["angles"]]
    check(c, "blocks", [([real(t[i]) for t in traces], [imag(t[i]) for t in traces]) for i in 1:length(modes)], 1e-10)
end
cases["ellipse"] = function (c)
    e = UncertainEllipse(complex.(as_floats(c["z"][1]), as_floats(c["z"][2])), as_matrix(c["p"]))
    check(c, "axes", (e.semi_major, e.semi_minor), 1e-12)
    check(c, "axes_covariance", covariance_matrix(e.axes_covariance), 1e-12)
    check(c, "deviations", finite.([e.phase_deviation; e.direction_deviation; e.tilt_deviations]), 1e-10)
    check(c, "flags", (e.has_axes, e.has_plane), 0)
    expects(c, "frame") && check(c, "frame", (e.phase, e.major_axis, e.minor_axis), 1e-12)
    expects(c, "sense") && check(c, "sense", (turning_sense(e), sense_probability(e)), 1e-12)
    expects(c, "normal") && check(c, "normal", (plane_normal(e), covariance_matrix(normal_covariance(e))), 1e-12)
end
passive_parts(p) = [(finite(x.margin), x.is_passive) for x in p.modes]
model_of(c, d = get(c.input, "is_discrete", false)) = StateSpaceModel((as_matrix(c[k]) for k in ("a", "b", "c", "d"))...; is_discrete = d)
cases["passive"] = function (c)
    m = model_of(c)
    check(c, "passivity", passive_parts(passivity(m)), 1e-9)
    check(c, "response", parts(response(m, 0.7)), 1e-12)
    check_result(() -> storage(m), c, "storage", 1e-9)
    expects(c, "frequency") && check(c, "frequency", finite(abs(worst(passivity(m)).frequency)), 1e-5)
    expects(c, "discretized") && (d = discretized(m, 3.0); check(c, "discretized", (d.a, d.b, d.c, d.d), 1e-12))
end
cases["passive_group"] = function (c)
    check(c, "passivity", passive_parts(passivity(model_of(c), group_of(c))), 1e-9)
    check(c, "full", passive_parts(passivity(model_of(c))), 1e-9)
end
cases["margin"] = function (c)
    m = StabilityMargin(as_matrix(c["a"]), isempty(c["generators"]) ? nothing : group_of(c); is_discrete = c["is_discrete"])
    check(c, "modes", [(x.margin, x.eigenvalue_margin) for x in m.modes], 1e-9)
    check(c, "margin", (margin(m), eigenvalue_margin(m), is_stable(m)), 1e-9)
    check(c, "size", is_stable(m) ? opnorm(smallest_perturbation(m)) : 0.0, 1e-9)
end

run_cases(c -> cases[c["kind"]](c), "symmetric_filters")
