# Robust loss functions: updates that wrong measurements cannot spoil.

"""
    RobustLoss

A distribution of the measurement errors with heavier tails than the normal one: [`HuberLoss`](@ref) or [`StudentTLoss`](@ref).

The numbers of a measurement form groups, such as the coordinates of one point. For a group of m numbers with the residual v and the noise R,
`s = v' R⁻¹ v` is the squared distance in standard deviations. The update looks for the state with the largest probability, and it uses R/w instead of
R, with a weight w(s) that is small for a distant group. A gate keeps or drops a measurement. A loss lowers its influence gradually.

A loss of your own needs the methods [`loss_weight`](@ref), [`loss_cost`](@ref) and [`loss_log_density`](@ref), and can have
[`loss_mean_share`](@ref).
"""
abstract type RobustLoss end

"""
    loss_weight(loss, square, size)

The weight w(s) of a group with `size` numbers.
"""
function loss_weight end
"""
    loss_cost(loss, square, size)

The loss ρ(s), which is s for normal errors. Its derivative is the weight.
"""
function loss_cost end
"""
    loss_log_density(loss, square, size)

The logarithm of the density of the residual in units of its standard deviations.
"""
function loss_log_density end
"""
    loss_mean_share(loss, size)

The mean of `w s / m` for errors that agree with R. The estimation of R divides by it.
"""
loss_mean_share(::RobustLoss, size) = 1.0

"""
    HuberLoss(threshold = nothing)

Normal errors up to a distance of `threshold` standard deviations. A more distant group pulls with a constant force.

There is one best state for a linear model. Without a threshold, 17.9 % of the correct groups are beyond it. For a single number, this is the common
threshold 1.345, which loses 5 % of the accuracy if all errors are normal.
"""
struct HuberLoss <: RobustLoss
    threshold::Union{Nothing,Float64}
    function HuberLoss(threshold::Union{Nothing,Real} = nothing)
        threshold === nothing || threshold > 0 || throw(ArgumentError("the threshold must be positive"))
        return new(threshold)
    end
end
# The probability that one normal number is within 1.345 standard deviations
const HUBER_PROBABILITY = 0.8213747654313257
const HUBER_THRESHOLDS = Dict{Int,Float64}()
const HUBER_LOCK = ReentrantLock()
threshold_for(l::HuberLoss, size) = l.threshold !== nothing ? l.threshold :
                                    lock(() -> get!(() -> sqrt(chi_squared_quantile(HUBER_PROBABILITY, size)), HUBER_THRESHOLDS, size), HUBER_LOCK)
loss_weight(l::HuberLoss, s, size) = (k = threshold_for(l, size); s <= k * k ? 1.0 : k / sqrt(s))
loss_cost(l::HuberLoss, s, size) = (k = threshold_for(l, size); s <= k * k ? float(s) : 2k * sqrt(s) - k * k)
loss_log_density(l::HuberLoss, s, size) = -0.5 * loss_cost(l, s, size) - huber_log_integral(threshold_for(l, size), size)
function loss_mean_share(l::HuberLoss, size)
    k = threshold_for(l, size)
    beyond = exp(log_gamma(0.5 * (size + 1)) - log_gamma(0.5 * size)) * sqrt(2) * k / size
    return incomplete_gamma(0.5 * size + 1, 0.5 * k^2)[1] + beyond * incomplete_gamma(0.5 * (size + 1), 0.5 * k^2)[2]
end
# The logarithm of the integral of exp(-ρ/2) over all residuals in units of their standard deviations
function huber_log_integral(k, size)
    # The part outside of the threshold is an incomplete gamma function.
    term = total = 1.0
    for j in 1:size-1
        term *= k * k / j
        total += term
    end
    outside = log(2) + 0.5 * size * log(pi) - log_gamma(0.5 * size) + log_gamma(float(size)) - 0.5 * k^2 - size * log(k) + log(total)
    inside = 0.5 * size * log(2pi) + log(incomplete_gamma(0.5 * size, 0.5 * k^2)[1])
    high, low = max(inside, outside), min(inside, outside)
    return high + log1p(exp(low - high))
end

"""
    StudentTLoss(degrees_of_freedom = 4)

Errors with Student's t distribution. A very distant group has almost no influence.

`degrees_of_freedom` is small for heavy tails, and the distribution is the normal one if it is infinite. R is the scale matrix of the distribution. The
covariance of the errors is larger by the factor ν / (ν − 2). There can be more than one best state, and the update finds the one near the prediction.
"""
struct StudentTLoss <: RobustLoss
    degrees_of_freedom::Float64
    function StudentTLoss(degrees_of_freedom::Real = 4.0)
        degrees_of_freedom > 0 || throw(ArgumentError("the degrees of freedom must be positive"))
        return new(degrees_of_freedom)
    end
end
loss_weight(l::StudentTLoss, s, size) = (l.degrees_of_freedom + size) / (l.degrees_of_freedom + s)
loss_cost(l::StudentTLoss, s, size) = (l.degrees_of_freedom + size) * log1p(s / l.degrees_of_freedom)
function loss_log_density(l::StudentTLoss, s, size)
    v = l.degrees_of_freedom
    return log_gamma(0.5 * (v + size)) - log_gamma(0.5 * v) - 0.5 * size * log(v * pi) - 0.5 * loss_cost(l, s, size)
end

# ------------------------------------------------------------------------------------------------------------------ for the filters

# The units of the residuals of each group. The errors of different groups must be independent.
struct GroupWhitening
    rows::Vector{Vector{Int}}
    factors::Vector{Matrix{Float64}}
end
function GroupWhitening(noise::Covariance, groups)
    n = dimension(noise)
    labels = groups === nothing ? fill(1, n) : groups
    length(labels) == n || throw(ArgumentError("each measured number needs a group"))
    rows = [findall(==(g), labels) for g in sort(unique(labels))]
    if length(rows) > 1
        p = noise.root * noise.root'
        d = sqrt.(diag(p))
        any(labels[i] != labels[j] && abs(p[i, j]) > 1e-10 * d[i] * d[j] for i in 1:n for j in 1:n) &&
            throw(ArgumentError("the errors of different groups must be independent"))
    end
    factors = try
        [Matrix{Float64}(whitening(Covariance(noise.root[r, :]))) for r in rows]
    catch error
        error isa ArgumentError || rethrow()
        throw(ArgumentError("a robust loss needs a noise without exact directions"))
    end
    return GroupWhitening(rows, factors)
end
# The squared distance s of each group
squares(g::GroupWhitening, residual) = [sum(abs2, w * residual[r]) for (w, r) in zip(g.factors, g.rows)]
# The noise R/w
function divide(g::GroupWhitening, noise::Covariance, weights)
    factors = ones(dimension(noise))
    for (r, w) in zip(g.rows, weights)
        factors[r] .= 1 / sqrt(w)
    end
    return scale_rows(noise, factors)
end
group_weights(l::RobustLoss, s, g::GroupWhitening) = Float64[loss_weight(l, x, length(r)) for (x, r) in zip(s, g.rows)]
total_loss(l::RobustLoss, s, g::GroupWhitening) = sum(loss_cost(l, x, length(r)) for (x, r) in zip(s, g.rows); init = 0.0)
# The difference between the logarithm of the density and the one of normal errors with the noise R/w
likelihood_correction(l::RobustLoss, s, weights, g::GroupWhitening) =
    sum(loss_log_density(l, x, length(r)) + 0.5 * (w * x + length(r) * (log(2pi) - log(w))) for (x, w, r) in zip(s, weights, g.rows); init = 0.0)

# The group of each number if every `size` numbers in a row belong together
group_labels(count, ::Nothing) = nothing
function group_labels(count, size::Integer)
    size >= 1 && count % size == 0 || throw(ArgumentError("the size of the groups must divide the number of values"))
    return [(i - 1) ÷ size + 1 for i in 1:count]
end

# The conditioning with the noise R/w at the weights that agree with the solution
struct RobustSolution
    conditioning::Conditioning
    noise::Covariance
    weights::Vector{Float64}
    loss::RobustLoss
    rows::Vector{Vector{Int}}
    is_converged::Bool
    correction::Float64     # what the loss adds to the logarithm of the likelihood
end
RobustSolution(c, noise, weights, s, loss, units::GroupWhitening, is_converged) =
    RobustSolution(c, noise, weights, loss, units.rows, is_converged, likelihood_correction(loss, s, weights, units))

# Repeats the solution with new weights until they do not change. Each step reduces the cost. With a `residual` that is already known from later
# measurements, the weights are the ones that belong to it.
function solve_robust(condition, innovation, noise::Covariance, loss::RobustLoss, groups, has_finite_start::Bool, residual = nothing)
    units = GroupWhitening(noise, groups)
    if residual !== nothing
        s = squares(units, residual)
        weights = group_weights(loss, s, units)
        r = divide(units, noise, weights)
        return RobustSolution(condition(r), r, weights, s, loss, units, true)
    end
    # With unknown directions the innovation says nothing yet, so all groups start with the same weight.
    weights = has_finite_start ? group_weights(loss, squares(units, innovation), units) : ones(length(units.rows))
    local r, c, s
    is_converged = false
    for _ in 1:500
        r = divide(units, noise, weights)
        c = condition(r)
        # The expected error of the measurement, R S⁻¹ e
        s = squares(units, r.root * (r.root' * (whitening_matrix(c)' * whiten(c, innovation))))
        next = group_weights(loss, s, units)
        is_converged = maximum(abs(a - b) / max(a, b) for (a, b) in zip(next, weights); init = 0.0) <= 1e-11
        is_converged && break
        weights = next
    end
    return RobustSolution(c, r, weights, s, loss, units, is_converged)
end
