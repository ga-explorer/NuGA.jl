# A Kalman filter for the sequences and harmonics of polyphase signals.

# With a robust loss, the weights need more iterations, and wrong samples among the first ones can only be found with more data.
const ROBUST_ITERATIONS = 20
const ROBUST_SAMPLES = 64
# With fewer states, one filter for all states is faster than one for each mode.
const MODE_DIMENSION = 80
const SYMMETRY_CHECK_STEPS = 50
const LAST_RESTART = 1 << 14

"""
    PolyphaseComponent(sequence, harmonic = 1.0, tone = 1)

One circle of a polyphase signal: `z e^{2πi k p / n}` in the phase p = 0 … n − 1, with a phasor z that turns at `harmonic · f`.

- `sequence`: the number k of the sequence. With the phase order abc of three phases, k = 0 is the zero sequence, k = 1 the negative and k = 2 the
  positive one, as in [`NuGA.Symmetry.sequence_label`](@ref).
- `harmonic`: the frequency as a multiple of the frequency f of the tone.
- `tone`: the index of the frequency f, if the signal has several independent ones.
"""
struct PolyphaseComponent
    sequence::Int
    harmonic::Float64
    tone::Int
end
PolyphaseComponent(sequence::Integer, harmonic::Real = 1.0) = PolyphaseComponent(sequence, harmonic, 1)
PolyphaseComponent(c::PolyphaseComponent) = c
PolyphaseComponent(c::Tuple) = PolyphaseComponent(c...)
PolyphaseComponent(c::NamedTuple) = PolyphaseComponent(c.sequence, get(c, :harmonic, 1.0), get(c, :tone, 1))

"""
    PolyphaseEstimate

The components of a signal at one time, with their covariance, from a [`PolyphaseTracker`](@ref).

The state `mean` has the numbers Re z and Im z of each component, after the frequencies if these are unknown. All phasors are peak values of one phase.
See [`phasors`](@ref), [`synchronous_phasors`](@ref), [`amplitudes`](@ref), [`amplitude_deviations`](@ref), [`phasor_covariance`](@ref),
[`tone_frequencies`](@ref), [`frequency_deviations`](@ref), [`phase_values`](@ref) and [`phase_phasors`](@ref).
"""
struct PolyphaseEstimate
    time::Float64
    components::Vector{PolyphaseComponent}
    phases::Int
    mean::Vector{Float64}
    covariance::Covariance{Float64}
    nominal::Vector{Float64}
    unknown::Int
end
"""The complex phasor z of each component. The signal of the phase p is the sum of `Re(z e^{2πi k p / n})`."""
phasors(e::PolyphaseEstimate) = (x = e.mean[e.unknown+1:end]; complex.(x[1:2:end], x[2:2:end]))
"""
The phasors in frames that turn at the given or first frequency of each component since the first sample. They are constant for a steady signal of
this frequency.
"""
synchronous_phasors(e::PolyphaseEstimate) = [z * cispi(-2 * c.harmonic * e.nominal[c.tone] * e.time) for (z, c) in zip(phasors(e), e.components)]
"""The amplitude of each component."""
amplitudes(e::PolyphaseEstimate) = abs.(phasors(e))
"""The standard deviation of each amplitude, to first order. It is not useful for an amplitude that is not larger."""
amplitude_deviations(e::PolyphaseEstimate) = map(enumerate(phasors(e))) do (i, z)
    p = phasor_covariance(e, i)
    is_finite(p) || return Inf
    z == 0 ? (isempty(p.root) ? 0.0 : opnorm(p.root)) : norm([real(z) imag(z)] * p.root) / abs(z)
end
"""The covariance of (Re z, Im z) for one component."""
phasor_covariance(e::PolyphaseEstimate, i::Integer) = e.covariance[e.unknown+2i-1:e.unknown+2i]
"""The frequency of each tone."""
tone_frequencies(e::PolyphaseEstimate) = e.unknown > 0 ? e.mean[1:e.unknown] : copy(e.nominal)
"""The standard deviation of each frequency, zero for known ones."""
frequency_deviations(e::PolyphaseEstimate) = e.unknown > 0 ? deviations(e.covariance)[1:e.unknown] : zero(e.nominal)
"""The values of all phases without the noise."""
phase_values(e::PolyphaseEstimate) = signal_matrix(e.components, e.phases, e.unknown) * e.mean
"""
    phase_phasors(estimate; harmonic = 1.0, tone = 1)

The phasor of each phase at one frequency, and the covariance of (Re, Im) of these n numbers.

The phasors describe the ellipse of this frequency in the space of the phases, see [`UncertainEllipse`](@ref).
"""
function phase_phasors(e::PolyphaseEstimate; harmonic::Real = 1.0, tone::Integer = 1)
    m = phase_matrix(e.components, e.phases, e.unknown, c -> c.harmonic == harmonic && c.tone == tone)
    v = m * e.mean
    return complex.(v[1:e.phases], v[e.phases+1:end]), propagate(e.covariance, m)
end

"""The matrix from the state to the real and the imaginary parts of the phases, for the chosen components."""
function phase_matrix(components, n, unknown, is_used)
    result = zeros(2n, unknown + 2 * length(components))
    for (i, c) in enumerate(components)
        is_used(c) || continue
        for p in 0:n-1
            s, co = sincospi(2 * mod(c.sequence * p, n) / n)
            result[[p + 1, n + p + 1], unknown+2i-1:unknown+2i] = [co -s; s co]
        end
    end
    return result
end
signal_matrix(components, n, unknown) = phase_matrix(components, n, unknown, c -> true)[1:n, :]

"""
    PolyphaseTracker(sampling_rate, frequency, components = nothing; noise, amplitude_noise, phases = 3, frequency_deviation = nothing,
                     frequency_noise = 0.0, start = nothing, keep_history = true, loss = nothing, group_size = nothing)

Follows the phasors of chosen sequences and harmonics of a polyphase signal, sample by sample.

The phasors turn at known frequencies, and their amplitude and phase change slowly by random steps. If the frequencies are known, this is a linear
filter, and its result is the best estimate. Otherwise the frequencies belong to the state. The tracker then solves the problem again from the start
after 4, 8, 16, … samples, until the errors are so small that the model is almost linear.

- `frequency`: the frequency of the only tone, or a vector with one for each tone. Tones that are closer than the resolution of a Fourier transform can
  be separated, if the number of components is right.
- `components`: a list of [`PolyphaseComponent`](@ref) or tuples (sequence, harmonic, tone). The default has all sequences at the fundamental.
- `noise`: the covariance of one sample of all phases, or one variance.
- `amplitude_noise`: how fast the phasors change, as the variance that Re z and Im z get in one second. It is one number or one for each component. A
  small value gives a smooth result, and a large one follows sudden changes. If it is not known, choose the value with the largest `log_likelihood`.
- `frequency_deviation`: the standard deviation of the first frequencies, or `nothing` if they are known. `frequency_noise` is the variance that they
  get in one second.
- `start`: the first phasors as a tuple of their complex values and a covariance. Without it they are unknown.
- `loss`: a [`RobustLoss`](@ref), which gives wrong samples a small weight. `group_size = 1` gives each phase its own weight, and without it a sample has
  one weight for all phases.

`noise` and `amplitude_noise` can be a [`NoiseEstimate`](@ref). If the frequencies are unknown, the estimates change only in [`fit_noise`](@ref).

Use `update!(tracker, sample; gate)` or [`track!`](@ref), then [`estimate`](@ref) or [`smooth`](@ref).

```jldoctest
julia> using NuGA.Filtering

julia> tracker = PolyphaseTracker(1000.0, 50.0; noise = 1e-4, amplitude_noise = 1e-3);

julia> for t in 0:19
           update!(tracker, [2cos(2pi * (0.05t - p / 3)) for p in 0:2])
       end

julia> round.(amplitudes(estimate(tracker)); digits = 6)
3-element Vector{Float64}:
 0.0
 0.0
 2.0
```
"""
mutable struct PolyphaseTracker
    sampling_rate::Float64
    phases::Int
    components::Vector{PolyphaseComponent}
    nominal::Vector{Float64}
    unknown::Int
    speeds::Vector{Float64}
    constant_step_noise::Union{Nothing,Covariance{Float64}}
    create_step_noise::Any
    matrix::Matrix{Float64}
    noise::Union{Covariance{Float64},EstimatedNoise}
    loss::Union{Nothing,RobustLoss}
    group_size::Union{Nothing,Int}
    start::Tuple{Vector{Float64},Covariance{Float64}}
    keep_history::Bool
    # With unknown frequencies, the samples are needed until the linear model at the estimate is good enough.
    samples::Union{Nothing,Vector{Vector{Float64}}}
    path::Union{Nothing,Vector{Vector{Float64}}}
    next_restart::Int
    count::Int
    steps_without_modes::Int
    is_complete::Bool
    transition::Union{Nothing,Tuple{Matrix{Float64},Vector{Float64}}}
    modes::Union{Nothing,ModeDecomposition}
    filter::Union{LinearKalmanFilter,SymmetricKalmanFilter}
end
function PolyphaseTracker(sampling_rate::Real, frequency, components = nothing; noise, amplitude_noise, phases::Integer = 3,
    frequency_deviation = nothing, frequency_noise = 0.0, start = nothing, keep_history::Bool = true, loss = nothing, group_size = nothing)
    nominal = Float64.(vcat(frequency))
    tones = length(nominal)
    components === nothing && (components = [(k, 1.0, i) for i in 1:tones for k in 0:phases-1])
    parts = PolyphaseComponent[PolyphaseComponent(c) for c in components]
    all(c.tone in 1:tones for c in parts) || throw(ArgumentError("a component has a tone without a frequency"))
    allunique((mod(c.sequence, phases), c.harmonic, c.tone) for c in parts) || throw(ArgumentError("a component occurs twice"))
    n, unknown = length(parts), frequency_deviation === nothing ? 0 : tones
    each(x, k) = x isa Real ? fill(Float64(x), k) : length(x) == k ? Float64.(x) : throw(ArgumentError("expected one number or $k numbers"))
    estimates = filter(x -> x isa EstimatedNoise, Any[noise, amplitude_noise])
    unknown > 0 && !all(is_fixed, estimates) && throw(ArgumentError("with unknown frequencies, the noise can only be estimated by fit_noise"))
    has_estimates = !isempty(estimates)
    of_phasors = amplitude_noise isa EstimatedNoise ? amplitude_noise : repeat(each(amplitude_noise, n); inner = 2)
    of_frequencies = covariance(unknown > 0 ? each(frequency_noise, tones) : zeros(0), unknown)
    create() = scale_rows(join_covariances(of_frequencies, covariance(of_phasors, 2n)), fill(sqrt(1 / sampling_rate), unknown + 2n))
    mean, p = zeros(2n), unknown_covariance(2n)
    if start !== nothing
        length(start[1]) == n || throw(ArgumentError("the start needs one phasor for each component"))
        mean, p = collect(Iterators.flatten((real(z), imag(z)) for z in start[1])), covariance(start[2], 2n)
    end
    if unknown > 0
        mean = [nominal; mean]
        p = Covariance(block_diagonal([Matrix(Diagonal(each(frequency_deviation, tones))), p.root]), [zeros(tones, size(p.unknown, 2)); p.unknown])
    end
    t = PolyphaseTracker(sampling_rate, phases, parts, nominal, unknown, [2pi * c.harmonic / sampling_rate for c in parts], has_estimates ? nothing : create(), create,
        signal_matrix(parts, phases, unknown), has_estimates ? noise : covariance(noise, phases), loss, group_size, (mean, p), keep_history, keep_history || unknown > 0 ? Vector{Float64}[] : nothing,
        unknown > 0 ? Vector{Float64}[] : nothing, unknown > 0 ? 4 : 0, 0, 0, true, nothing, nothing,
        LinearKalmanFilter(mean, p; keep_history = keep_history && unknown == 0))
    unknown > 0 || (t.transition = linearize(t, mean))
    unknown == 0 && length(mean) >= MODE_DIMENSION && !has_estimates && loss === nothing && use_modes!(t)
    return t
end
function Base.getproperty(t::PolyphaseTracker, name::Symbol)
    name === :log_likelihood && return getfield(t, :filter).log_likelihood
    name === :step_noise && return t.constant_step_noise === nothing ? t.create_step_noise() : t.constant_step_noise
    return getfield(t, name)
end
learner_of(t::PolyphaseTracker) = learner_of(t.filter)
"""The components at the time of the last sample, as a [`PolyphaseEstimate`](@ref). The first sample has the time 0."""
estimate(t::PolyphaseTracker) = estimate_at(t, max(t.count - 1, 0), t.filter.mean, t.filter.covariance)
estimate_at(t::PolyphaseTracker, step, mean, p) = PolyphaseEstimate(step / t.sampling_rate, t.components, t.phases, mean, p, t.nominal, t.unknown)

# ------------------------------------------------------------------------------------------------------------- the model

"""The matrix F and the vector c of `x' = F x + c` at a state."""
function linearize(t::PolyphaseTracker, x)
    u, n = t.unknown, length(x)
    f, c = eye(n), zeros(n)
    frequencies = u > 0 ? x[1:u] : t.nominal
    for (i, part) in enumerate(t.components)
        rows = u+2i-1:u+2i
        s, co = sincos(t.speeds[i] * frequencies[part.tone])
        f[rows, rows] = [co -s; s co]
        if u > 0
            a, b = f[rows, rows] * x[rows]
            slope = t.speeds[i] * [-b, a]
            f[rows, part.tone] = slope
            c[rows] = -slope * frequencies[part.tone]
        end
    end
    return f, c
end
"""One filter for each mode of the shift of the phases, if the noise has this symmetry."""
function use_modes!(t::PolyphaseTracker)
    turns = block_diagonal([realify([unit_turn(c.sequence, t.phases);;]) for c in t.components])
    modes = ModeDecomposition(FiniteMatrixGroup("shift of the phases", [turns]))
    f = try
        f = SymmetricKalmanFilter(modes, t.start[1], t.start[2]; keep_history = t.keep_history)
        split_step!(f, t.transition[1], t.step_noise, nothing)
        split_measurement!(f, t.matrix, t.noise)
        f
    catch error
        error isa ArgumentError || rethrow()
        return t
    end
    t.modes, t.filter = modes, f
    return t
end
unit_turn(k, n) = cispi(2 * mod(k, n) / n)

# ------------------------------------------------------------------------------------------------------------- the filter

"""
    update!(tracker::PolyphaseTracker, sample; gate = nothing)

Uses the next sample of all phases. The values that are NaN are missing. `gate` is the probability of the outlier test, such as 0.999. A rejected sample
counts as missing.
"""
function update!(t::PolyphaseTracker, sample::AbstractVector; gate = nothing)
    length(sample) == t.phases || throw(ArgumentError("expected $(t.phases) values"))
    if t.filter isa SymmetricKalmanFilter
        any(isnan, sample) && change_filter!(t, (m, p) -> LinearKalmanFilter(m, p; keep_history = false))
    elseif t.modes !== nothing && !any(isnan, sample)
        # The influence of a missing value decays, and the covariance gets its symmetry back.
        t.steps_without_modes += 1
        t.steps_without_modes % SYMMETRY_CHECK_STEPS == 0 && change_filter!(t, (m, p) -> SymmetricKalmanFilter(t.modes, m, p; keep_history = false))
    end
    if t.count > 0
        f, c = t.transition === nothing ? linearize(t, t.filter.mean) : t.transition
        predict!(t.filter, f, t.step_noise; offset = t.unknown > 0 ? c : nothing)
    end
    t.count += 1
    result = update_with_loss!(t, t.filter, sample; gate)
    t.samples === nothing || push!(t.samples, result.is_accepted ? copy(sample) : fill(NaN, t.phases))
    if t.path !== nothing
        push!(t.path, t.filter.mean)
        t.count == t.next_restart && restart!(t)
    end
    return result
end
function update_with_loss!(t::PolyphaseTracker, f, sample; gate = nothing, state = nothing, loss = t.loss)
    loss === nothing && return update!(f, sample, t.matrix, t.noise; gate)
    return update_linear!(f, sample, t.matrix, t.noise; gate, loss, t.group_size, residual = state === nothing ? nothing : sample - t.matrix * state)
end
function change_filter!(t::PolyphaseTracker, create)
    f = try
        create(t.filter.mean, t.filter.covariance)
    catch error
        error isa ArgumentError || rethrow()
        return
    end
    f.log_likelihood = t.filter.log_likelihood
    t.filter, t.is_complete = f, false
    return
end

"""
Replaces the estimate by the most probable one.

The first estimates are bad, because the phasors and the frequencies are both uncertain. The linear model at them can lead the filter to a wrong
frequency. After 4, 8, 16, … samples, the phasors for the present frequencies are a good start for a new solution with all samples. This ends when the
errors are so small that the model is almost linear.
"""
function restart!(t::PolyphaseTracker)
    start = first.(filter_path(t, fill(t.filter.mean, t.count); is_frequency_known = true)[1])
    # The Huber loss has one best path in the linear model. The result is a safe start for a loss that can have several.
    t.loss === nothing || t.loss isa HuberLoss || (start = first.(refine(t, start, ROBUST_ITERATIONS, HuberLoss())[1]))
    path, f = refine(t, start, t.loss === nothing ? 6 : ROBUST_ITERATIONS)
    t.filter = LinearKalmanFilter(f.mean, f.covariance; keep_history = false)
    t.filter.log_likelihood, t.filter.noise_learner = f.log_likelihood, f.noise_learner
    t.path = first.(path)
    is_sure = t.count >= LAST_RESTART
    if is_finite(f.covariance) && !is_sure && (t.loss === nothing || t.count >= ROBUST_SAMPLES)
        now = estimate(t)
        sizes, errors = zeros(t.unknown), zeros(t.unknown)
        for (c, a, d) in zip(t.components, amplitudes(now), amplitude_deviations(now))
            sizes[c.tone] += a^2
            errors[c.tone] = max(errors[c.tone], d)
        end
        is_sure = all(errors .< 0.1 .* sqrt.(sizes))
    end
    t.next_restart = is_sure ? 0 : 2 * t.count
    is_sure && !t.keep_history && ((t.samples, t.path) = (nothing, nothing))
    return
end

"""
    track!(tracker, samples; gate = nothing)

Uses many samples, the rows of a matrix, and returns the estimate after each of them.
"""
track!(t::PolyphaseTracker, samples::AbstractMatrix; gate = nothing) = [(update!(t, collect(z); gate); estimate(t)) for z in eachrow(samples)]

"""
    smooth(tracker::PolyphaseTracker; max_iterations = 10)

The estimates at the times of all samples, given all samples up to now. With unknown frequencies or a robust loss, the model is linearised
again at the new path until the path is the most probable one.
"""
function smooth(t::PolyphaseTracker; max_iterations::Integer = 10)
    t.keep_history || throw(ArgumentError("the tracker was made without a history"))
    t.count == 0 && return PolyphaseEstimate[]
    if t.unknown > 0
        path = refine(t, t.path, max_iterations + 1)[1]
    else
        path = t.is_complete ? [(g.mean, g.covariance) for g in smooth(t.filter)] : filter_path(t, nothing)[1]
        t.loss === nothing || (path = refine(t, first.(path), max_iterations + 1)[1])
    end
    return [estimate_at(t, k - 1, m, p) for (k, (m, p)) in enumerate(path)]
end
"""Linearises the model at the smoothed path again and again until the path does not change."""
function refine(t::PolyphaseTracker, path, max_iterations, loss = t.loss)
    estimates, f = filter_path(t, path; loss)
    for i in 1:max_iterations
        change = maximum(norm((x - m) ./ max.(deviations(p), 1e-300)) for (x, (m, p)) in zip(path, estimates))
        (change < 1e-6 || i == max_iterations) && break
        path = first.(estimates)
        estimates, f = filter_path(t, path; loss)
    end
    return estimates, f
end
"""The smoothed estimates of one filter for all states, linearised at a path if there is one, and this filter. With a robust loss, the
weights are the ones at the path, except in the first run, which knows only the frequency."""
function filter_path(t::PolyphaseTracker, path; is_frequency_known::Bool = false, loss = t.loss)
    (mean, p), noise, u = t.start, t.step_noise, t.unknown
    if is_frequency_known
        mean = [path[1][1:u]; mean[u+1:end]]
        keep = Diagonal([i > u ? 1.0 : 0.0 for i in eachindex(mean)])
        p, noise = Covariance(keep * p.root, p.unknown), Covariance(keep * noise.root)
    end
    f = LinearKalmanFilter(mean, p)
    for (k, z) in enumerate(t.samples)
        if k > 1
            matrix, offset = t.transition === nothing ? linearize(t, path[k-1]) : t.transition
            predict!(f, matrix, noise; offset)
        end
        update_with_loss!(t, f, z; state = path === nothing || is_frequency_known ? nothing : path[k], loss)
    end
    return [(g.mean, g.covariance) for g in smooth(f)], f
end
