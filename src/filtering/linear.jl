# The linear Kalman filter and its smoother, with square roots.

"""One step in time `x' = F x + c + w`, with the estimate before it."""
struct LinearStep
    mean::Vector{Float64}
    covariance::Covariance
    matrix::Matrix{Float64}
    offset::Vector{Float64}
    noise::Covariance
end

"""The backward pass. The next state acts as an exact measurement of this state with the noise of the step."""
function smooth_backward(steps, last)
    result = Tuple{Any,Covariance}[last]
    for s in reverse(steps)
        next_mean, next_covariance = result[end]
        c = Conditioning(s.covariance, s.matrix, s.noise)
        k = gain(c)
        # The next state is in the range of the prediction, up to rounding errors.
        e = next_mean - (s.matrix * s.mean + s.offset)
        push!(result, (s.mean + k * e, propagate(next_covariance, k) + c.posterior))
    end
    return reverse(result)
end

"""
What a measurement said about the state.

- `innovation`: the measured values minus their prediction.
- `normalized_innovation`: the innovation as independent numbers with variance 1.
- `log_likelihood`: the logarithm of the density of the measurement. Directions that were unknown before add no infinite constant.
- `is_accepted`: false if the outlier test rejected the measurement.
- `is_converged`: false if the iterated update did not converge.
- `weights`: with a robust loss, the weight of each group of numbers. A small weight belongs to a wrong measurement.
"""
struct UpdateResult
    innovation::Vector{Float64}
    normalized_innovation::Vector{Float64}
    log_likelihood::Float64
    is_accepted::Bool
    is_converged::Bool
    weights::Union{Nothing,Vector{Float64}}
end
UpdateResult(innovation, normalized, density; is_accepted = true, is_converged = true, weights = nothing) =
    UpdateResult(innovation, normalized, density, is_accepted, is_converged, weights)
rejected(r::UpdateResult) = UpdateResult(r.innovation, r.normalized_innovation, r.log_likelihood, false, r.is_converged, r.weights)
degrees_of_freedom(r::UpdateResult) = length(r.normalized_innovation)
"""For a correct filter, a sample of the χ² distribution with `degrees_of_freedom(result)`."""
normalized_innovation_squared(r::UpdateResult) = sum(abs2, r.normalized_innovation)
is_outlier(r::UpdateResult, gate) = gate !== nothing && degrees_of_freedom(r) > 0 &&
                                    normalized_innovation_squared(r) > chi_squared_quantile(gate, degrees_of_freedom(r))
check_choice(gate, loss) = gate === nothing || loss === nothing || throw(ArgumentError("choose a gate or a robust loss, not both"))

# The conditioning for a normal or a robust measurement, the noise that it used, the result, and the robust solution. `create(noise)` makes the first one.
function condition(create, innovation, noise::Covariance, loss, groups, has_finite_start, sizes = zero(innovation), residual = nothing)
    if loss === nothing || isempty(innovation)
        c = create(noise)
        y = whiten(c, innovation, sizes)
        return c, noise, UpdateResult(innovation, y, log_likelihood(c, y)), nothing
    end
    s = solve_robust(create, innovation, noise, loss, groups, has_finite_start, residual)
    y = whiten(s.conditioning, innovation, sizes)
    density = log_likelihood(s.conditioning, y) + s.correction
    return s.conditioning, s.noise, UpdateResult(innovation, y, density; is_converged = s.is_converged, weights = s.weights), s
end

"""
    LinearKalmanFilter(mean, covariance; keep_history = true)

The Kalman filter for `x' = F x + c + w` and `z = H x + c + v`.

The covariances of the start and of the noises are a [`Covariance`](@ref), a matrix, a vector of variances or one variance. They can be singular. A
start with unknown directions needs no large numbers: `unknown_covariance(n)`. A noise can also be a [`NoiseEstimate`](@ref), which the filter then
improves with each measurement.

```jldoctest
julia> using NuGA.Filtering

julia> filter = LinearKalmanFilter([0.0, 0.0], unknown_covariance(2));

julia> for z in (0.0, 1.0, 2.0)
           predict!(filter, [1.0 1.0; 0.0 1.0])
           update!(filter, [z], [1.0 0.0], 0.01)
       end

julia> round.(filter.mean; digits = 9)
2-element Vector{Float64}:
 2.0
 1.0
```
"""
mutable struct LinearKalmanFilter
    mean::Vector{Float64}
    covariance::Covariance
    log_likelihood::Float64
    history::Union{Nothing,Vector{LinearStep}}
    noise_learner::Union{Nothing,NoiseLearner}      # what the measurements say about the noises that are a NoiseEstimate
end
LinearKalmanFilter(mean::AbstractVector, p; keep_history::Bool = true) =
    LinearKalmanFilter(Float64.(mean), covariance(p, length(mean)), 0.0, keep_history ? LinearStep[] : nothing, nothing)
dimension(f::LinearKalmanFilter) = length(f.mean)
"""The mean and the covariance of a filter as a [`Gaussian`](@ref)."""
estimate(f::LinearKalmanFilter) = Gaussian(f.mean, f.covariance)

"""
    predict!(filter::LinearKalmanFilter, matrix, noise = nothing; offset = nothing, noise_matrix = nothing)

One step in time, `x' = F x + c + G w`. `noise` is the covariance of w, and G is 1 if it is not given.
"""
function predict!(f::LinearKalmanFilter, matrix::AbstractMatrix, noise = nothing; offset = nothing, noise_matrix = nothing)
    size(matrix, 2) == dimension(f) || throw(ArgumentError("the matrix needs one column for each coordinate of the state"))
    n = size(matrix, 1)
    q = noise_matrix === nothing ? covariance(noise, n) : propagate(covariance(noise, size(noise_matrix, 2)), noise_matrix)
    c = offset === nothing ? zeros(n) : Float64.(offset)
    f.history === nothing || push!(f.history, LinearStep(f.mean, f.covariance, matrix, c, without_sources(q)))
    f.noise_learner = learner_for(f.noise_learner, q, dimension(f))
    f.noise_learner === nothing || learn_step!(f.noise_learner, matrix, q)
    f.mean = matrix * f.mean + c
    f.covariance = propagate(f.covariance, matrix) + without_sources(q)
    return f
end

"""
    update!(filter::LinearKalmanFilter, measured, matrix, noise; offset = nothing, gate = nothing, loss = nothing, group_size = nothing)

The measurement `z = H x + c + v`. The result is an [`UpdateResult`](@ref).

The values that are NaN are missing. `gate` is a probability such as 0.999. A measurement is rejected if a correct one would be nearer to its
prediction with this probability.

`loss` is a [`RobustLoss`](@ref) that lowers the influence of wrong values. Then every `group_size` numbers in a row get a common weight, or all numbers if
it is not given. Use 1 for independent sensors. The filter cannot recognise a wrong value before the state is known, and it does not change old weights.
[`smooth`](@ref) of a [`KalmanFilter`](@ref) does.
"""
update!(f::LinearKalmanFilter, measured::AbstractVector, matrix::AbstractMatrix, noise; options...) = update_linear!(f, measured, matrix, noise; options...)
# With a known residual, the weights of the loss are the ones that belong to it.
function update_linear!(f::LinearKalmanFilter, measured, matrix, noise; offset = nothing, gate = nothing, loss = nothing, group_size = nothing,
    residual = nothing)
    check_choice(gate, loss)
    size(matrix) == (length(measured), dimension(f)) || throw(ArgumentError("the matrix must fit the measured numbers and the state"))
    r = covariance(noise, length(measured))
    z = offset === nothing ? Float64.(measured) : measured - offset
    h, present = matrix, .!isnan.(z)
    groups = loss === nothing ? nothing : group_labels(length(z), group_size)
    if !all(present)
        z, h, r = z[present], h[present, :], select_rows(r, present)
        groups === nothing || (groups = groups[present])
        residual === nothing || (residual = residual[present])
    end
    e = z - h * f.mean
    c, r, result, solution = condition(q -> Conditioning(f.covariance, h, q), e, r, loss, groups, is_finite(f.covariance),
        abs.(z) + abs.(h) * abs.(f.mean), residual)
    is_outlier(result, gate) && return rejected(result)
    f.noise_learner = learner_for(f.noise_learner, r, dimension(f))
    f.noise_learner === nothing || learn_measurement!(f.noise_learner, c, h, r, e, solution)
    f.mean = f.mean + shift(c, e, result.normalized_innovation)
    f.covariance = c.posterior
    f.log_likelihood += result.log_likelihood
    return result
end
"""The update of a linear filter with a measurement as a projection, as an [`UpdateGeometry`](@ref). It does not change the filter."""
update_as_blade(f::LinearKalmanFilter, measured, matrix, noise) = UpdateGeometry(f.mean, f.covariance, measured, matrix, noise)

"""
    smooth(filter)

The estimates at the start and after each step in time, given all measurements up to now.

Robust measurements of a [`LinearKalmanFilter`](@ref) keep the weights that they had in the filter. A [`KalmanFilter`](@ref) finds new ones.
"""
function smooth(f::LinearKalmanFilter)
    f.history === nothing && throw(ArgumentError("the filter was made without a history"))
    return [Gaussian(m, p) for (m, p) in smooth_backward(f.history, (f.mean, f.covariance))]
end
