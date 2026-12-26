# Estimation of the noise covariances from the measurements, while a filter runs or from recorded data.
#
# The filter carries the derivatives of its mean and its covariance by the unknown noise. They give the derivative g of the logarithm of the
# likelihood and Fisher's information J for each measurement. The running estimate takes the step J⁻¹ g with the information of all measurements up to
# now, which is the recursive method of maximum likelihood. `fit_noise` repeats the filter over recorded data until the likelihood is the largest one.

"""
    NoiseEstimate(start; structure = :full, confidence = 1.0, memory = nothing)
    NoiseEstimate(dimension, variance; options...)

A noise covariance that a filter estimates. It takes the place of the covariance in the functions of the filters.

`start` is a first guess: a [`Covariance`](@ref), a positive definite matrix or a vector of variances. `structure` says what can change:

- `:full`: the whole matrix,
- `:diagonal`: the variance of each coordinate, if the start is a diagonal matrix,
- `:scale`: one factor for the whole matrix,
- a group of [`NuGA.Symmetry`](@ref): all matrices that commute with it, if the start commutes with it.

`confidence` is the number of samples that the guess is worth. `memory` is the number of measurements after which old ones are forgotten, for noise that
changes slowly. Without it, the noise is constant and all measurements count. Choose the start rather too large than too small, because the filter
recognises a noise that is too large faster.

The errors of n similar objects in one measurement, such as n markers, can share one estimate for a single object.

See also [`noise_matrix`](@ref), [`variance_deviations`](@ref), [`through`](@ref), [`fit_noise`](@ref).

```jldoctest
julia> using NuGA.Filtering

julia> r = NoiseEstimate(1, 1.0);

julia> filter = LinearKalmanFilter([0.0], unknown_covariance(1));

julia> for k in 1:400
           update!(filter, [isodd(k) ? 5.1 : 4.9], [1.0;;], r)
       end

julia> isapprox(noise_matrix(r)[1], 0.01; rtol = 0.05)
true
```
"""
mutable struct NoiseEstimate <: EstimatedNoise
    root::Matrix{Float64}
    basis::Vector{Matrix{Float64}}
    # Fisher's information about the relative changes of the covariance, in the coordinates of the structure
    information::Matrix{Float64}
    memory::Union{Nothing,Float64}
    is_fixed::Bool      # true to use the present value without changing it
end
function NoiseEstimate(start::AbstractMatrix{<:Real}; structure = :full, confidence::Real = 1.0, memory::Union{Nothing,Real} = nothing)
    confidence > 0 || throw(ArgumentError("the confidence must be positive"))
    memory === nothing || memory >= 2 || throw(ArgumentError("the memory must have at least two measurements"))
    root, basis = noise_root(start), structure_basis(structure, start)
    return NoiseEstimate(root, basis, 0.5 * confidence * eye(length(basis)), memory, false)
end
NoiseEstimate(start::Covariance; options...) = NoiseEstimate(covariance_matrix(start); options...)
NoiseEstimate(start::AbstractVector{<:Real}; options...) = NoiseEstimate(Matrix(Diagonal(Float64.(start))); options...)
NoiseEstimate(n::Integer, variance::Real; options...) = NoiseEstimate(fill(Float64(variance), n); options...)
# The symmetric root, which keeps every structure
function noise_root(p)
    is_square = size(p, 1) == size(p, 2) > 0
    f = is_square && all(>(0), diag(p)) ? eigen(Symmetric(0.5 * (p + p'))) : nothing
    f !== nothing && f.values[1] > 1e-14 * f.values[end] || throw(ArgumentError("the noise must have a positive definite covariance"))
    return (f.vectors .* sqrt.(f.values)') * f.vectors'
end

dimension(e::NoiseEstimate) = size(e.root, 1)
# The number of independent changes that the structure allows
parameter_count(e::NoiseEstimate) = length(e.basis)
"""The present value of a [`NoiseEstimate`](@ref) as a matrix."""
noise_matrix(e::NoiseEstimate) = e.root * e.root'
"""The standard deviation of the error of each variance on the diagonal of the [`noise_matrix`](@ref) of a [`NoiseEstimate`](@ref)."""
function variance_deviations(e::NoiseEstimate)
    rows = reduce(hcat, diag.(changes_of(e)))
    return sqrt.(max.(diag(rows * (e.information \ rows')), 0.0))
end
# The changes of the covariance for the coordinates of the structure
changes_of(e::NoiseEstimate) = [e.root * b * e.root for b in e.basis]
combination(e::NoiseEstimate, step) = sum(step .* e.basis)
# Changes the covariance to C (1 + X) C, and returns the matrix T of the new directions in terms of the old ones.
function change!(e::NoiseEstimate, step)
    old = e.root
    e.root = noise_root(old * (I + combination(e, step)) * old)
    turn = old \ e.root
    return [dot(b, turn * a * turn') for a in e.basis, b in e.basis]
end
Base.show(io::IO, e::NoiseEstimate) = print(io, "NoiseEstimate(", noise_matrix(e), ")")

"""
    MappedNoise

The noise `G w` for a noise w with an estimated covariance, from [`through`](@ref). The filters read the present value when they use it.
"""
struct MappedNoise <: EstimatedNoise
    estimate::NoiseEstimate
    matrix::Matrix{Float64}
end
dimension(m::MappedNoise) = size(m.matrix, 1)
"""
    through(estimate::NoiseEstimate, matrix)

The covariance of `G w` for a noise w with this covariance, for example the noise of an acceleration that changes a velocity and a position. It remembers
the estimate.
"""
function through(e::NoiseEstimate, matrix::AbstractMatrix)
    size(matrix, 2) == dimension(e) || throw(ArgumentError("the matrix needs one column for each coordinate of the noise"))
    return MappedNoise(e, matrix)
end
function covariance(e::NoiseEstimate, n::Integer)
    d = dimension(e)
    n % d == 0 || throw(ArgumentError("expected a covariance of $n coordinates, not of $d"))
    one = with_sources(Covariance(e.root), NoiseSource[(e, eye(d))])
    return n == d ? one : join_covariances(fill(one, n ÷ d)...)
end
covariance(m::MappedNoise, n::Integer) = sized(with_sources(Covariance(m.matrix * m.estimate.root), NoiseSource[(m.estimate, m.matrix)]), n)
is_fixed(e::NoiseEstimate) = e.is_fixed
is_fixed(m::MappedNoise) = m.estimate.is_fixed

# The step after k measurements is GAIN / k times the one of a single measurement. With 1, a bad start would have an influence for a very long time.
# With 2, the final standard deviation is 15 % larger than the smallest possible one.
const NOISE_GAIN = 2.0

# An orthonormal basis of the symmetric matrices X with which the covariance C (1 + X) C keeps its structure
function structure_basis(structure, start)
    n = size(start, 1)
    structure === :scale && return [eye(n) / sqrt(n)]
    if structure === :diagonal
        isdiag(start) || throw(ArgumentError("the start of a diagonal noise must be a diagonal matrix"))
        return [Matrix(Diagonal(e)) for e in eachcol(eye(n))]
    end
    full = Matrix{Float64}[]
    for i in 1:n, j in 1:i
        m = zeros(n, n)
        m[i, j] = m[j, i] = i == j ? 1.0 : sqrt(0.5)
        push!(full, m)
    end
    structure === :full && return full
    structure isa SymmetryGroup || throw(ArgumentError("the structure must be :full, :diagonal, :scale or a group"))
    maximum(abs, average(structure, start) - start) <= 1e-9 * maximum(abs, start) || throw(ArgumentError("the start does not have the symmetry of the group"))
    means = [average(structure, a) for a in full]
    projection = [dot(a, b) for a in means, b in full]
    f = eigen(Symmetric(0.5 * (projection + projection')))
    return [sum(v .* full) for (value, v) in zip(f.values, eachcol(f.vectors)) if value > 0.5]
end

# The derivatives of a filter by the noise estimates that it uses, and what they say about the noise
mutable struct NoiseLearner
    estimates::Vector{NoiseEstimate}
    means::Matrix{Float64}                  # one column for each parameter
    covariances::Vector{Matrix{Float64}}
    information::Matrix{Float64}
    count::Int                              # the number of measurements that changed the estimates
    score::Vector{Float64}                  # the derivative of the logarithm of the likelihood, if the noise is fixed
    fisher::Matrix{Float64}                 # the information of the measurements alone, if the noise is fixed
end
NoiseLearner(n::Integer) = NoiseLearner(NoiseEstimate[], zeros(n, 0), Matrix{Float64}[], zeros(0, 0), 0, Float64[], zeros(0, 0))
# The present learner, or a new one when the first noise appears that a filter has to estimate
learner_for(learner, noise::Covariance, n) = learner === nothing && !isempty(noise.sources) ? NoiseLearner(n) : learner

function range_of(l::NoiseLearner, estimate::NoiseEstimate)
    start = 0
    for e in l.estimates
        e === estimate && break
        start += parameter_count(e)
    end
    return start+1:start+parameter_count(estimate)
end
# The derivatives of a noise covariance by all parameters
function noise_changes!(l::NoiseLearner, noise::Covariance)
    for (e, _) in noise.sources
        any(x -> x === e, l.estimates) && continue
        n, k = size(l.means, 1), parameter_count(e)
        push!(l.estimates, e)
        l.means = [l.means zeros(n, k)]
        append!(l.covariances, [zeros(n, n) for _ in 1:k])
        append!(l.score, zeros(k))
        l.information, l.fisher = block_diagonal([l.information, e.information]), block_diagonal([l.fisher, zeros(k, k)])
    end
    n = dimension(noise)
    result = [zeros(n, n) for _ in l.covariances]
    for (e, m) in noise.sources, (i, d) in zip(range_of(l, e), changes_of(e))
        result[i] += m * d * m'
    end
    return result
end
# The state gets other coordinates, and its dependence on the noise is forgotten.
function restart!(l::NoiseLearner, n::Integer)
    l.means = zeros(n, size(l.means, 2))
    l.covariances = [zeros(n, n) for _ in l.covariances]
    return l
end
# A linear change of the coordinates of the state
function change_coordinates!(l::NoiseLearner, f)
    l.means = f * l.means
    l.covariances = [f * p * f' for p in l.covariances]
    return l
end
function learn_step!(l::NoiseLearner, f, noise::Covariance)
    added = noise_changes!(l, noise)
    change_coordinates!(l, f)
    l.covariances += added
    return l
end
# The measurement with the derivative H, and the noise that was used. `solution` is the one of a robust update.
function learn_measurement!(l::NoiseLearner, c::Conditioning, h, noise::Covariance, innovation, solution = nothing)
    added = noise_changes!(l, noise)
    isempty(added) && return l
    k, w = gain(c), whitening_matrix(c)
    spread = [h * p * h' + a for (p, a) in zip(l.covariances, added)]
    offset = -h * l.means
    y, whitened, moves = w * innovation, [w * s * w' for s in spread], w * offset
    traces = tr.(whitened)
    if solution !== nothing
        # Correct errors with weights below 1 would look too small.
        part = zeros(dimension(noise))
        for r in solution.rows
            part[r] .= loss_mean_share(solution.loss, length(r)) - 1
        end
        if any(!iszero, part)
            of_noise = w * (part .* (noise.root * noise.root')) * w'
            traces += [dot(w * a * w', of_noise') for a in added]
        end
    end
    score = [0.5 * (dot(y, a, y) - t) for (a, t) in zip(whitened, traces)] - moves' * y
    fisher = [0.5 * dot(a, b) for a in whitened, b in whitened] + moves' * moves
    # The state after the measurement
    rest = I - k * h
    l.means += reduce(hcat, [(p * h' * w' - k * s * w') * y for (p, s) in zip(l.covariances, spread)]) + k * offset
    l.covariances = [rest * p * rest' + k * a * k' for (p, a) in zip(l.covariances, added)]
    return learn!(l, score, fisher)
end
function learn!(l::NoiseLearner, score, fisher)
    l.score += score
    l.fisher += fisher
    free = reduce(vcat, [fill(!e.is_fixed, parameter_count(e)) for e in l.estimates])
    any(free) && any(!iszero, fisher) || return l
    l.count += 1
    # The first information comes from a bad noise, so its influence decays.
    first = 1 - (NOISE_GAIN - 1) / max(l.count, 2 * NOISE_GAIN)
    keep = reduce(vcat, [fill(sqrt(e.memory === nothing ? first : min(first, 1 - 1 / e.memory)), parameter_count(e)) for e in l.estimates])
    l.information = keep .* l.information .* keep' + fisher
    step = zeros(length(free))
    step[free] = l.information[free, free] \ score[free]
    return change_estimates!(l, step)
end
# Changes all estimates. One step at most doubles or halves each variance.
function change_estimates!(l::NoiseLearner, step)
    turn, spread = eye(length(step)), inv(l.information)
    for e in l.estimates
        e.is_fixed && continue
        part = range_of(l, e)
        low, high = extrema(eigvals(Symmetric(combination(e, step[part]))))
        turn[part, part] = change!(e, step[part] / max(1.0, high, -2low))
        e.information = inv(spread[part, part])
    end
    l.means = l.means * turn'
    l.covariances = [sum(turn[i, :] .* l.covariances) for i in axes(turn, 1)]
    return l
end

"""
The result of [`fit_noise`](@ref).

- `log_likelihood`: the largest logarithm of the likelihood.
- `filter`: the filter with the final noise after all measurements, for example for [`smooth`](@ref).
- `iterations`: the number of steps.
- `is_converged`: false if the steps ended before the likelihood was the largest one.
"""
struct NoiseFit{F}
    log_likelihood::Float64
    filter::F
    iterations::Int
    is_converged::Bool
end

"""
    fit_noise(run, estimates; max_iterations = 50, tolerance = 1e-6)

Finds the noise with the largest likelihood for recorded data, and returns a [`NoiseFit`](@ref).

`run()` makes a filter, gives it all the data, and returns it. The filter must use the `estimates`, a vector of [`NoiseEstimate`](@ref), which hold the
result at the end. Their information is then the one of the data, and [`variance_deviations`](@ref) tells how well the data determine each variance.

For a linear filter, the derivatives are exact. For a nonlinear one, they leave out the change of the linearisation, so the result can differ from the
largest likelihood by a small part of its standard deviation. `tolerance` is the size of the last step in standard deviations.
"""
function fit_noise(run, estimates; max_iterations::Integer = 50, tolerance::Real = 1e-6)
    list = NoiseEstimate[estimates...]
    before = [e.is_fixed for e in list]
    try
        foreach(e -> e.is_fixed = true, list)
        return fit_fixed(run, list, max_iterations, tolerance)
    finally
        foreach((e, fixed) -> e.is_fixed = fixed, list, before)
    end
end
fit_noise(run, estimate::NoiseEstimate; options...) = fit_noise(run, [estimate]; options...)
function fit_fixed(run, estimates, max_iterations, tolerance)
    now, iterations, is_converged = run(), 0, false
    ends = cumsum(parameter_count.(estimates))
    parts = [stop-parameter_count(e)+1:stop for (e, stop) in zip(estimates, ends)]
    local fisher
    while true
        learner = learner_of(now)
        learner !== nothing && all(e -> any(x -> x === e, learner.estimates), estimates) ||
            throw(ArgumentError("the filter does not use all of the estimates"))
        rows = reduce(vcat, [range_of(learner, e) for e in estimates])
        score, fisher = learner.score[rows], learner.fisher[rows, rows]
        # Directions that the data say almost nothing about get a small extra information.
        fisher += 1e-9 * max(tr(fisher), 1e-300) * I
        step = fisher \ score
        expected = dot(step, score)
        is_converged = !(expected > tolerance^2)
        (is_converged || iterations == max_iterations) && break
        size = 1.0
        for (e, part) in zip(estimates, parts)
            low, high = extrema(eigvals(Symmetric(combination(e, step[part]))))
            size = max(size, high / 3, -low / 0.75)
        end
        factor, roots, trial = 1 / size, [e.root for e in estimates], nothing
        while factor > 1e-4 / size
            for (e, part, root) in zip(estimates, parts, roots)
                e.root = root
                change!(e, factor * step[part])
            end
            trial = run()
            density_of(trial) >= density_of(now) - 1e-12 * abs(density_of(now)) && break
            trial = nothing
            factor /= 2
        end
        if trial === nothing
            foreach((e, root) -> e.root = root, estimates, roots)
            is_converged = expected < 1e-4
            break
        end
        gained = density_of(trial) - density_of(now)
        now = trial
        iterations += 1
        # If a variance goes to zero, the steps do not become small, but the likelihood reaches its limit.
        is_converged = gained <= 1e-9 * max(1.0, abs(density_of(now)))
        is_converged && break
    end
    # The marginal information of each estimate, given that the others are uncertain too
    spread = inv(fisher)
    for (e, part) in zip(estimates, parts)
        e.information = inv(spread[part, part])
    end
    return NoiseFit(density_of(now), now, iterations, is_converged)
end
# The learner and the likelihood of a filter
learner_of(f) = hasproperty(f, :noise_learner) ? f.noise_learner : nothing
density_of(f) = f.log_likelihood
