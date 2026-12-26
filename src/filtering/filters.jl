# The Kalman filter and the smoother for every kind of state.

"""
    StateMeasurement(function, measured::Gaussian; invariant_side = nothing, groups = nothing)
    StateMeasurement(function, value, noise; invariant_side = nothing, group_size = nothing)

A measured value of a function of the state.

`function` gets the state as a tangent and returns numbers, vectors, a versor or a blade. For the unscented update it gets plain states. `measured` is
the measured [`Gaussian`](@ref). If it is a versor or a blade, the curvature of the space of the measurement is included, because the derivative of the
difference is exact. The second form is for measured numbers. The values that are NaN are missing.

`invariant_side` is the side of the versor error for which the measurement has a derivative that does not depend on the estimate, if there is one.

`groups` has a number for each measured number. Those with the same one belong together, such as the coordinates of one point, and a robust loss gives them
a common weight. In the second form, every `group_size` numbers in a row belong to one object. Without groups, all numbers belong together.
"""
struct StateMeasurement{F,G<:Gaussian}
    f::F
    measured::G
    invariant_side::Union{Nothing,Symbol}
    needs_rates::Bool   # the numbers belong to a basis that can jump from one state to the next, so there is no unscented update
    groups::Union{Nothing,Vector{Int}}
end
StateMeasurement(f, measured::Gaussian; invariant_side = nothing, needs_rates::Bool = false, groups = nothing) =
    StateMeasurement(f, measured, invariant_side, needs_rates, groups)
function StateMeasurement(f, value, noise; invariant_side = nothing, group_size = nothing, needs_rates::Bool = false)
    z = value isa Real ? [Float64(value)] : Vector{Float64}(vec(value))
    r = covariance(noise, length(z))
    present, groups = findall(!isnan, z), group_labels(length(z), group_size)
    length(present) == length(z) && return StateMeasurement(f, Gaussian(z, r); invariant_side, needs_rates, groups)
    function only_present(x)
        v, rates = read_numbers(f(x))
        return rates === nothing ? v[present] : NumbersWithRates(v[present], rates[present, :])
    end
    return StateMeasurement(only_present, Gaussian(z[present], select_rows(r, present)); invariant_side, needs_rates,
        groups = groups === nothing ? nothing : groups[present])
end

# The measured value minus the predicted value, in the coordinates of the measured value
function residual(m::StateMeasurement, x)
    s = m.measured.states
    return -difference(s, m.measured.mean, read_rates(s, m.f(x))[1])
end
# The residual and the derivative of the prediction by the coordinates of the state
function linearize(m::StateMeasurement, states::StateSpace, x)
    s = m.measured.states
    y, rates = read_rates(s, m.f(with_rates(states, x, eye(dimension(states)))))
    d = difference(s, m.measured.mean, y)
    rates = something(rates, zeros(dimension(s), dimension(states)))
    s isa VectorStates || (rates = move_derivative_at(s, m.measured.mean, d, y) \ rates)
    return -d, rates
end

# One step in time: evaluate(x) returns the next state, the derivative F, and the noise there. For an unscented step, `cross` is a common root
# (before, after) of the two states, and the noise.
struct FilteredStep
    evaluate::Any
    before::Gaussian
    after::Gaussian
    cross::Any
end
# A measurement with the loss that it had
const UsedMeasurement = Tuple{StateMeasurement,Union{Nothing,RobustLoss}}

const UPDATE_MODES = (:iterated, :single_step, :invariant, :unscented, :quadrature)
checked_mode(mode) = mode in UPDATE_MODES ? mode : throw(ArgumentError("the mode of an update must be one of $(join(UPDATE_MODES, ", "))"))

"""
    KalmanFilter(start::Gaussian; mode = :iterated, gate = nothing, loss = nothing, keep_history = true, quadrature_order = 5)

The Kalman filter for the states of a [`StateSpace`](@ref). `start` is the uncertain first state. `gate` is the default probability of the outlier test,
such as 0.999, or nothing for no test. `loss` is the default [`RobustLoss`](@ref), which lowers the influence of wrong measurements, or nothing for normal
errors. The current [`Gaussian`](@ref) is [`estimate`](@ref)`(filter)`.

A noise can be a [`NoiseEstimate`](@ref), which the filter then improves with each measurement.

The `mode` says how a measurement changes the estimate:

- `:iterated`: the measurement is linearised at the new estimate, so the estimate is the most probable state.
- `:single_step`: the measurement is linearised once, at the prediction.
- `:invariant`: the invariant extended Kalman filter. The measurement is linearised once, with the versor error on the side where the derivative does
  not depend on the estimate, and the coordinates of the covariance stay as they are.
- `:unscented`: the function is evaluated at sample points. It needs no derivative.
- `:quadrature`: the function is evaluated at the points of Gauss's rule with `quadrature_order` points in each direction. This is more accurate for
  functions that are far from linear, but the number of points grows exponentially with the dimension of the state.

# Example

```julia
states = MotorStates(PGaGeometricSpace(3))
start = Gaussian(states, identity_similitude(states.model.space), covariance_of(states; linear = 1.0, angular = 0.2))
filter = KalmanFilter(start)
landmark = StateMeasurement(x -> decode_point(GeometryCalculus(states.model, x), map_subspace(x, point(states.model, [1, 0, 0]))), [1.1, 0.4, 0.0], 0.01)
update!(filter, landmark)
estimate(filter).mean
```
"""
mutable struct KalmanFilter
    estimate::Gaussian
    mode::Symbol
    gate::Union{Nothing,Float64}
    loss::Union{Nothing,RobustLoss}
    quadrature_order::Int
    log_likelihood::Float64
    start::Gaussian
    steps::Union{Nothing,Vector{FilteredStep}}
    measurements::Vector{Vector{UsedMeasurement}}
    has_plain_functions::Bool
    noise_learner::Union{Nothing,NoiseLearner}      # what the measurements say about the noises that are a NoiseEstimate
end
function KalmanFilter(start::Gaussian; mode::Symbol = :iterated, gate = nothing, loss = nothing, keep_history::Bool = true, quadrature_order::Integer = 5)
    check_choice(gate, loss)
    steps = keep_history ? FilteredStep[] : nothing
    return KalmanFilter(start, checked_mode(mode), gate, loss, quadrature_order, 0.0, start, steps, [UsedMeasurement[]], false, nothing)
end
"""The current [`Gaussian`](@ref) of a filter."""
estimate(f::KalmanFilter) = f.estimate
# A new history
function restart!(f::KalmanFilter, start::Gaussian)
    f.estimate = f.start = start
    f.steps = f.steps === nothing ? nothing : FilteredStep[]
    f.measurements = [UsedMeasurement[]]
    f.has_plain_functions = false
    f.noise_learner === nothing || restart!(f.noise_learner, dimension(start))
    return f
end

"""
    predict!(filter, function, noise = nothing; unscented = false, quadrature_order = nothing)

One step in time. `function` gets the state as a tangent and returns the next state.

`noise` is the covariance of the coordinates of the next state, or a function that returns it for a state. With `unscented` or a `quadrature_order` the
function gets plain states, at sigma points or at the points of Gauss's rule.
"""
function predict!(k::KalmanFilter, f::Function, noise = nothing; unscented::Bool = false, quadrature_order::Union{Nothing,Integer} = nothing)
    s = k.estimate.states
    n = dimension(s)
    known = noise isa Function ? nothing : covariance(noise, n)
    noise_at(x) = known === nothing ? covariance(noise(x), n) : known
    if unscented || quadrature_order !== nothing
        g = k.estimate
        points, weights, changes = quadrature_order === nothing ? sigma_points(g) : quadrature_points(g, quadrature_order)
        mean, roots = weighted_mean(s, [read_rates(s, f(x))[1] for x in points], weights)
        q = noise_at(g.mean)
        inputs, plain = changes .* sqrt.(weights)', without_sources(q)
        learn_step!(k, () -> roots * pinv(inputs), q)
        return advance!(k, FilteredStep(nothing, g, Gaussian(s, mean, Covariance(compress(roots)) + plain), (inputs, roots, plain)))
    end
    return predict_with!(k, function (x)
        y, rates = read_rates(s, f(with_rates(s, x, eye(n))))
        return y, something(rates, zeros(n, n)), noise_at(x)
    end)
end
"""
    predict_with!(evaluate, filter)

One step in time with a derivative in closed form. `evaluate(x)` returns the next state, the matrix of the change of the next state for a change of x,
and the [`Covariance`](@ref) of the noise in the coordinates of the next state.
"""
predict_with!(evaluate, k::KalmanFilter) = predict_with!(k, evaluate)
function predict_with!(k::KalmanFilter, evaluate::Function)
    g = k.estimate
    y, f, q = evaluate(g.mean)
    learn_step!(k, () -> f, q)
    return advance!(k, FilteredStep(evaluate, g, Gaussian(g.states, y, propagate(g.covariance, f) + without_sources(q)), nothing))
end
function learn_step!(k::KalmanFilter, matrix, noise::Covariance)
    k.noise_learner = learner_for(k.noise_learner, noise, dimension(k.estimate.states))
    k.noise_learner === nothing || learn_step!(k.noise_learner, matrix(), noise)
    return
end
function advance!(k::KalmanFilter, step::FilteredStep)
    k.estimate = step.after
    k.steps === nothing || (push!(k.steps, step); push!(k.measurements, UsedMeasurement[]))
    return k
end

"""
    update!(filter, measurement; mode = filter.mode, gate, loss)

Uses a [`StateMeasurement`](@ref) and returns an [`UpdateResult`](@ref). A `gate` or a `loss` replaces the default ones of the filter.
"""
function update!(k::KalmanFilter, m::StateMeasurement; mode::Symbol = k.mode, gate = missing, loss = missing)
    gate === missing && loss === missing && ((gate, loss) = (k.gate, k.loss))
    gate, loss = coalesce(gate, nothing), coalesce(loss, nothing)
    check_choice(gate, loss)
    g, result, learn = updated(k.estimate, m, checked_mode(mode), k.quadrature_order, loss)
    is_outlier(result, gate) && return rejected(result)
    k.noise_learner = learner_for(k.noise_learner, m.measured.covariance, dimension(k.estimate.states))
    k.noise_learner === nothing || learn(k.noise_learner)
    k.estimate = g
    k.log_likelihood += result.log_likelihood
    if k.steps !== nothing
        push!(k.measurements[end], (m, loss))
        mode in (:unscented, :quadrature) && (k.has_plain_functions = true)
    end
    return result
end

# ------------------------------------------------------------------------------------------------------------------- the smoother

"""
    smooth(filter; max_iterations = 50, tolerance = 1e-9)

The estimates at the start and after each step in time, given all measurements up to now.

A backward pass over the filter comes first. Then all steps and measurements are linearised again at the new path, until the path is the most probable
one. Robust measurements get new weights there. `max_iterations = 0` keeps the result of the backward pass.
"""
function smooth(k::KalmanFilter; max_iterations::Integer = 50, tolerance::Real = 1e-9)
    k.steps === nothing && throw(ArgumentError("the filter was made without a history"))
    s = k.estimate.states
    path = backward_pass(k)
    (k.has_plain_functions || any(step -> step.evaluate === nothing, k.steps)) && return path
    states = [g.mean for g in path]
    problem = SmoothingProblem(s, k.start, k.steps, k.measurements)
    weights_at(x) = [loss === nothing ? floored_factor(p, 1e-6 * positive_sizes(p.root)) : GroupWhitening(p, groups)
                     for (_, p, loss, groups) in problem_terms(problem, x)]
    cost_of(x, weights) = sum(loss === nothing ? sum(abs2, w * r) : total_loss(loss, squares(w, r), w)
                              for ((r, _, loss), w) in zip(problem_terms(problem, x), weights))
    for _ in 1:max_iterations
        # The noise of a step can depend on the state, so each linearisation needs its own weights.
        weights = weights_at(states)
        cost = cost_of(states, weights)
        changes = solve_linearized(problem, states)
        size = maximum(norm(g.mean ./ positive_sizes(g.covariance.root)) for g in changes)
        factor = 1.0
        while true
            trial_cost = or_infinite(() -> cost_of([move(s, x, factor * g.mean) for (x, g) in zip(states, changes)], weights))
            (trial_cost <= cost * (1 + 1e-12) + 1e-12 || factor < 1e-6) && break
            factor /= 2
        end
        path = [moved(Gaussian(s, x, g.covariance), factor * g.mean) for (x, g) in zip(states, changes)]
        states = [g.mean for g in path]
        factor * size <= tolerance && break
    end
    return path
end
# The value of a function, or ∞ if a step leaves its domain
function or_infinite(f)
    try
        return f()
    catch problem
        problem isa InterruptException && rethrow()
        return Inf
    end
end
function backward_pass(k::KalmanFilter)
    s, result = k.estimate.states, Gaussian[k.estimate]
    for step in Iterators.reverse(k.steps)
        now, later = step.before, result[end]
        d = difference(s, step.after.mean, later.mean)
        back = propagate(later.covariance, inv(move_derivative_at(s, step.after.mean, d, later.mean)))
        c = if step.cross === nothing
            _, f, q = step.evaluate(now.mean)
            Conditioning(now.covariance, f, q)
        else
            here, there, q = step.cross
            Conditioning(Covariance(here), zeros(dimension(s), dimension(s)), q, there)
        end
        g = gain(c)
        push!(result, moved(Gaussian(s, now.mean, propagate(back, g) + c.posterior), g * d))
    end
    return reverse(result)
end
positive_sizes(root) = [(d = norm(r); d > 0 ? d : 1.0) for r in eachrow(root)]

# All steps and measurements of a filter as one least-squares problem
struct SmoothingProblem
    states::StateSpace
    start::Gaussian
    steps::Vector{FilteredStep}
    measurements::Vector{Vector{UsedMeasurement}}
end
# The residuals with their covariances, losses and groups
function problem_terms(p::SmoothingProblem, path)
    s = p.states
    terms = Tuple{Vector{Float64},Covariance{Float64},Any,Any}[(difference(s, p.start.mean, path[1]), p.start.covariance, nothing, nothing)]
    for (i, step) in enumerate(p.steps)
        image, _, q = step.evaluate(path[i])
        push!(terms, (difference(s, image, path[i+1]), q, nothing, nothing))
    end
    for (x, group) in zip(path, p.measurements), (m, loss) in group
        push!(terms, (residual(m, x), m.measured.covariance, dimension(m.measured) > 0 ? loss : nothing, m.groups))
    end
    return terms
end
# The change of each state in the problem that is linearised at the path, and its covariance there
function solve_linearized(p::SmoothingProblem, path)
    s = p.states
    d = difference(s, p.start.mean, path[1])
    j = move_derivative_at(s, p.start.mean, d, path[1])
    f = LinearKalmanFilter(-j * d, propagate(p.start.covariance, j))
    for (k, x) in enumerate(path)
        for (m, loss) in p.measurements[k]
            r, h = linearize(m, s, x)
            noise = without_sources(m.measured.covariance)
            if loss !== nothing && !isempty(r)
                units = GroupWhitening(noise, m.groups)
                noise = divide(units, noise, group_weights(loss, squares(units, r), units))
            end
            update!(f, r, h, noise)
        end
        k <= length(p.steps) || break
        image, matrix, q = p.steps[k].evaluate(x)
        d = difference(s, image, path[k+1])
        j = move_derivative_at(s, image, d, path[k+1])
        predict!(f, -j * start_derivative(s, image, d) * matrix, propagate(without_sources(q), j); offset = -j * d)
    end
    return smooth(f)
end
# A matrix W with WᵀW = (P + diag(floor²))⁻¹, without the unknown directions
function floored_factor(p::Covariance, floor)
    root = compress([p.root Diagonal(floor)])
    w = LowerTriangular(root) \ eye(Base.size(root, 1))
    if !is_finite(p)
        q = thin_qr(w * p.unknown)[1]
        w -= q * (q' * w)
    end
    return Matrix(w)
end

# -------------------------------------------------------------------------------------------------------------------- the updates

# The new estimate, the result, and a function that tells a NoiseLearner about the update
function updated(prior::Gaussian, m::StateMeasurement, mode::Symbol, order::Integer, loss)
    mode === :unscented && return update_with_points(prior, m, sigma_points(prior)..., loss)
    mode === :quadrature && return update_with_points(prior, m, quadrature_points(prior, order)..., loss)
    if mode === :invariant
        (m.invariant_side === nothing || !(prior.states isa AbstractVersorStates)) && throw(ArgumentError("this measurement or this state has no invariant update"))
        s = prior.states
        s.side === m.invariant_side && return update_once(prior, m, loss, false)
        g, result, learn = update_once(with_side(prior, m.invariant_side), m, loss, false)
        there, back = is_body(s) ? (prior.mean, get_inverse(g.mean)) : (get_inverse(prior.mean), g.mean)
        function learn_on_side(l)
            change_coordinates!(l, adjoint_matrix(s, there))
            learn(l)
            change_coordinates!(l, adjoint_matrix(s, back))
        end
        return with_side(g, s.side), result, learn_on_side
    end
    (mode === :single_step || prior.states isa VectorStates && dimension(m.measured) == 0) && return update_once(prior, m, loss)
    return update_iterated(prior, m, loss)
end
function update_once(prior::Gaussian, m::StateMeasurement, loss, moves_covariance::Bool = true)
    s, x = prior.states, prior.mean
    r, h = linearize(m, s, x)
    c, noise, result, solution = condition(q -> Conditioning(prior.covariance, h, q), r, m.measured.covariance, loss, m.groups, is_finite(prior.covariance))
    change = shift(c, r, result.normalized_innovation)
    function learn(l)
        learn_measurement!(l, c, h, noise, r, solution)
        moves_covariance && change_coordinates!(l, move_derivative(s, x, change))
    end
    moves_covariance && return moved(Gaussian(s, x, c.posterior), change), result, learn
    return Gaussian(s, move(s, x, change), c.posterior), result, learn
end
# Gauss-Newton steps from the prediction. A step that does not reduce the sum of the squares is halved.
function update_iterated(prior::Gaussian, m::StateMeasurement, loss)
    s, x, p, noise = prior.states, prior.mean, prior.covariance, m.measured.covariance
    r, h = linearize(m, s, x)
    innovation = r
    units = positive_sizes([p.root p.unknown])
    size = positive_sizes([h * p.root h * p.unknown noise.root])
    # Exact parts get a small deviation in the sum of the squares. The steps use the true noise.
    softened = noise + covariance_from_deviations(1e-6 * size)
    w1, w2 = floored_factor(p, 1e-12 * units), floored_factor(noise, 1e-6 * size)
    dimension(m.measured) == 0 && (loss = nothing)
    units_of_groups = loss === nothing ? nothing : GroupWhitening(noise, m.groups)
    fit_of(residual) = loss === nothing ? sum(abs2, w2 * residual) : total_loss(loss, squares(units_of_groups, residual), units_of_groups)
    cost_of(change, residual) = sum(abs2, w1 * change) + fit_of(residual)
    change, is_converged = zeros(dimension(s)), false
    cost, changes, ways = cost_of(change, r), Vector{Float64}[], Vector{Float64}[]
    used, weights = noise, nothing
    local c, y, e
    for k in 1:(loss === nothing ? 100 : 500)
        if loss !== nothing
            # With unknown directions the first residual says nothing yet, so all groups start with the same weight.
            weights = k > 1 || is_finite(p) ? group_weights(loss, squares(units_of_groups, r), units_of_groups) : ones(Base.length(units_of_groups.rows))
            used = divide(units_of_groups, noise, weights)
        end
        c = Conditioning(p, h, used)
        e = r + h * change
        rounding = abs.(r) + abs.(h) * abs.(change)
        contradiction = nothing
        try
            y = whiten(c, e, rounding)
        catch problem
            problem isa ArgumentError || rethrow()
            # Exact conditions can contradict each other in the linear problem and agree at the solution.
            contradiction = problem
            c = Conditioning(p, h, softened)
            y = whiten(c, e, rounding)
        end
        way = shift(c, e, y) - change
        length = norm(way ./ units)
        if length <= 1e-9
            contradiction === nothing || throw(contradiction)
            change, is_converged = change + way, true
            break
        end
        push!(changes, change ./ units)
        push!(ways, way ./ units)
        # Large residuals make the steps converge slowly or not at all. Then the last steps give a better one.
        steps = [0.5^k * way for k in 0:19]
        Base.length(ways) > 1 && length > 0.1 * norm(ways[end-1]) && pushfirst!(steps, units .* accelerated(last(changes, 6), last(ways, 6)))
        found = false
        for step in steps
            trial = change + step
            local r2, h2
            new_cost = or_infinite() do
                r2, h2 = linearize(m, s, move(s, x, trial))
                cost_of(trial, r2)
            end
            isfinite(new_cost) && (new_cost <= cost * (1 + 1e-10) || length <= 1e-6) || continue
            change, cost, r, h, found = trial, new_cost, r2, h2 * move_derivative(s, x, trial), true
            break
        end
        found || break
    end
    solution = loss === nothing ? nothing : RobustSolution(c, used, weights, squares(units_of_groups, r), loss, units_of_groups, is_converged)
    density = log_likelihood(c, y) + (solution === nothing ? 0.0 : solution.correction)
    function learn(l)
        learn_measurement!(l, c, h, used, e, solution)
        change_coordinates!(l, move_derivative(s, x, change))
    end
    return moved(Gaussian(s, x, c.posterior), change), UpdateResult(innovation, y, density; is_converged, weights), learn
end
# The step to the point where the way to the next estimate is zero, if it is a linear function of the estimate
function accelerated(changes, ways)
    c, w = reduce(hcat, changes), reduce(hcat, ways)
    d = diff(w; dims = 2)
    f = full_svd(d)
    k = rank_of(f.S, 1e-10 * maximum(f.S; init = 0.0))
    x = f.V[:, 1:k] * ((f.U[:, 1:k]' * w[:, end]) ./ f.S[1:k])
    return w[:, end] - (diff(c; dims = 2) + d) * x
end
function update_with_points(prior::Gaussian, m::StateMeasurement, points, weights, changes, loss)
    m.needs_rates && throw(ArgumentError("this measurement has no update with sample points"))
    s, to = prior.states, m.measured.states
    mean, roots = weighted_mean(to, [read_rates(to, m.f(x))[1] for x in points], weights)
    r, noise = difference(to, mean, m.measured.mean), m.measured.covariance
    to isa VectorStates || (noise = propagate(noise, inv(move_derivative_at(to, mean, r, m.measured.mean))))
    here, zero_matrix = Covariance(changes .* sqrt.(weights)'), zeros(dimension(to), dimension(s))
    c, used, result, solution = condition(q -> Conditioning(here, zero_matrix, q, roots), r, noise, loss, m.groups, true)
    change = shift(c, r, result.normalized_innovation)
    function learn(l)
        learn_measurement!(l, c, roots * pinv(here.root), used, r, solution)
        change_coordinates!(l, move_derivative(s, prior.mean, change))
    end
    return moved(Gaussian(s, prior.mean, c.posterior), change), result, learn
end

# ------------------------------------------------------------------------------------------------------------- uncertain versors

const VersorGaussian = Gaussian{<:AbstractVersorStates}
function with_side(g::VersorGaussian, side::Symbol)
    s = g.states
    s.side === checked_side(side) && return g
    x = side === :world ? g.mean : get_inverse(g.mean)
    return Gaussian(with_side(s, side), g.mean, propagate(g.covariance, adjoint_matrix(s, x)))
end
"""
    compose(second::Gaussian, first::Gaussian)

The product `X₂ X₁` of two independent uncertain versors, which applies `first` = X₁ first.
"""
function compose(a::VersorGaussian, first::VersorGaussian)
    s, b = a.states, with_side(first, a.states.side)
    p = is_body(s) ? propagate(a.covariance, adjoint_matrix(s, get_inverse(b.mean))) + b.covariance :
        a.covariance + propagate(b.covariance, adjoint_matrix(s, a.mean))
    return Gaussian(s, compose(a.mean, b.mean), p)
end
"""The inverse of an uncertain versor, with the error on the same side."""
function get_inverse(g::VersorGaussian)
    s, back = g.states, get_inverse(g.mean)
    return Gaussian(s, back, propagate(g.covariance, adjoint_matrix(s, is_body(s) ? g.mean : back)))
end
Base.inv(g::VersorGaussian) = get_inverse(g)
"""
    fuse(a::Gaussian, b::Gaussian)

The combination of two independent estimates of the same state.
"""
function fuse(a::Gaussian, b::Gaussian)
    f = KalmanFilter(a; keep_history = false)
    update!(f, StateMeasurement(identity, b))
    return f.estimate
end
