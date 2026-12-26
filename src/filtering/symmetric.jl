# Linear filters for systems with a symmetry.
#
# If the matrices of a system commute with a group, the filter commutes with it too. Each mode of the group then has its own small filter. A mode
# that the space contains several times in the same way has several estimates, but only one covariance and gain.

"""
    average_covariance(covariance, group)

The mean of `g P g'` over a group, the nearest covariance that has the symmetry.
"""
average_covariance(p::Covariance, g::SymmetryGroup) = covariance_from_matrix(average(g, covariance_matrix(p)))
average_covariance(p::AbstractMatrix, g::SymmetryGroup) = average_covariance(covariance_from_matrix(p), g)

"""
Orthonormal bases of subspaces that every matrix commuting with the group maps to themselves. Together they span the space, and they are as small as
possible.
"""
invariant_subspaces(g::SymmetryGroup) = [b for mode in ModeDecomposition(g) for b in real_bases(mode)]

real_form(a::AbstractMatrix{<:Real}) = Matrix{Float64}(a)
real_form(a::AbstractMatrix{<:Complex}) = realify(a)
"""The real columns that span the values Re(a z) of all complex vectors z."""
real_columns(a::AbstractMatrix{<:Real}) = Matrix{Float64}(a)
real_columns(a::AbstractMatrix{<:Complex}) = [real(a) -imag(a)]

"""The independent numbers `y = T z` for each repetition of a mode, with `y = h x + v` and noise of variance 1."""
struct MeasurementPart
    turns::Vector{Matrix}
    matrix::Matrix
end
struct SplitMeasurement
    parts::Vector{MeasurementPart}
    rest::Matrix{Float64} # the matrix of the numbers that say nothing about the state
    volume::Float64
end

"""The matrices of a linear system in the coordinates of the modes."""
struct SymmetricSystem
    modes::ModeDecomposition
    tolerance::Float64
    analysis::Vector{Vector{Matrix}}
    parts::Vector{Int} # A complex coordinate stands for two real ones.
end
SymmetricSystem(group, tolerance) = (m = modes_of(group); SymmetricSystem(m, tolerance, [analysis(x) for x in m], [x.type == REAL ? 1 : 2 for x in m]))
dimension(s::SymmetricSystem) = dimension(s.modes.group)

function split_covariance(s::SymmetricSystem, p::Covariance, name)
    result, total, count_unknown = Covariance[], zeros(dimension(s), dimension(s)), 0
    for (mode, u, k) in zip(s.modes, s.analysis, s.parts)
        scale = sqrt(k * length(u))
        root = reduce(hcat, [v * p.root for v in u]) / scale
        lost = zeros(eltype(root), size(root, 1), 0)
        if !is_finite(p)
            f = svd(reduce(hcat, [v * p.unknown for v in u]))
            rank = rank_of(f.S, 1e-10 * maximum(row_norms(p.unknown)))
            # The length of the directions keeps the constant of the likelihood.
            lost = f.U[:, 1:rank] .* (f.S[1:rank]' ./ scale)
            count_unknown += rank * k * length(u)
        end
        part = propagate(Covariance(root, lost), eye(size(root, 1)))
        push!(result, part)
        total += mode_operator(mode, part.root * part.root')
    end
    full = p.root * p.root'
    (maximum(abs, total - full; init = 0.0) > s.tolerance * maximum(abs, full; init = 0.0) || count_unknown != size(p.unknown, 2)) &&
        throw(ArgumentError("the covariance of the $name does not have the symmetry. See average_covariance."))
    return result
end
function split_matrix(s::SymmetricSystem, matrix, name)
    size(matrix) == (dimension(s), dimension(s)) || throw(ArgumentError("$name needs the size of the state"))
    parts = blocks(s.modes, matrix)
    maximum(abs, matrix - mode_operator(s.modes, parts); init = 0.0) > s.tolerance * maximum(abs, matrix; init = 0.0) &&
        throw(ArgumentError("$name does not commute with the group"))
    return parts
end
function split_measurement(s::SymmetricSystem, h, noise)
    # Independent numbers with variance 1. The parts that belong to different repetitions are orthogonal.
    w = whitening(covariance(noise, size(h, 1)))
    white = w * h
    split_matrix(s, white' * white, "H' R⁻¹ H")
    scale = opnorm(white)
    parts, spans = MeasurementPart[], [zeros(size(h, 1), 0)]
    for (u, k) in zip(s.analysis, s.parts)
        seen = [white * v' for v in u]
        f = svd(seen[1])
        kept = 1:rank_of(f.S, 1e-10 * scale)
        axes_ = [sqrt(k) * (x * (f.V[:, kept] ./ f.S[kept]')) for x in seen]
        append!(spans, real_columns.(axes_))
        push!(parts, MeasurementPart([a' * w for a in axes_], f.S[kept] .* f.Vt[kept, :] / sqrt(k)))
    end
    used = reduce(hcat, spans)
    rest = full_svd(used).U[:, size(used, 2)+1:end]'
    return SplitMeasurement(parts, rest * w, logabsdet(w)[1])
end
split_vector(s::SymmetricSystem, x) = [reduce(hcat, [v * x for v in u]) for u in s.analysis]
joined_vector(s::SymmetricSystem, parts) = sum(real(v' * z[:, i]) for (u, z) in zip(s.analysis, parts) for (i, v) in enumerate(u))
"""The covariance of the whole state from the one of each mode."""
function joined_covariance(s::SymmetricSystem, parts)
    collect_columns(columns) = reduce(hcat, [real_columns(v' * c) for (u, c) in zip(s.analysis, columns) for v in u])
    return Covariance(collect_columns([p.root for p in parts]), collect_columns([p.unknown for p in parts]))
end

"""The steady state of the filter of one mode. The blocks are the ones of [`block`](@ref)."""
struct ModeSteadyState
    mode::Mode
    prediction::Covariance
    estimate::Covariance
    closed_loop::Matrix
end
"""
The steady state of a filter with a symmetry, from [`symmetric_steady_state`](@ref). The covariances, K H and `closed_loop = F (1 − K H)` belong to
the operator class. `modes` has a [`ModeSteadyState`](@ref) for each mode.
"""
struct SymmetricSteadyState
    prediction::Covariance{Float64}
    estimate::Covariance{Float64}
    gain::Matrix{Float64}
    closed_loop::Matrix{Float64}
    is_stable::Bool
    modes::Vector{ModeSteadyState}
end

"""
    symmetric_steady_state(group, matrix, noise, measurement_matrix, measurement_noise; tolerance = 1e-9)

The result of [`steady_state`](@ref) for a system with a symmetry, with one small problem for each mode.

The arguments are the ones of [`FilterStep`](@ref). It is an error if they do not have the symmetry.
"""
function symmetric_steady_state(group, f::AbstractMatrix, noise, h::AbstractMatrix, measurement_noise; tolerance::Real = 1e-9)
    system = SymmetricSystem(group, tolerance)
    n = dimension(system)
    split = split_measurement(system, h, measurement_noise)
    modes, total_gain, stable = ModeSteadyState[], zeros(n, size(h, 1)), true
    for (mode, u, b, q, part) in zip(system.modes, system.analysis, split_matrix(system, f, "the matrix F"),
        split_covariance(system, covariance(noise, n), "noise"), split.parts)
        small = steady_state(FilterStep(real_form(b), Covariance(real_form(q.root)), real_form(part.matrix), 1.0))
        k = same_field(b, small.gain)
        total_gain += sum(real(v' * k * t) for (v, t) in zip(u, part.turns))
        push!(modes, ModeSteadyState(mode, same_field(b, small.prediction), same_field(b, small.estimate), same_field(b, small.closed_loop)))
        stable &= small.is_stable
    end
    return SymmetricSteadyState(joined_covariance(system, [m.prediction for m in modes]), joined_covariance(system, [m.estimate for m in modes]),
        total_gain, f * (I - total_gain * h), stable, modes)
end
# From the real form back to a complex matrix or covariance, if the block is complex
same_field(::AbstractMatrix{<:Real}, a) = a
function same_field(::AbstractMatrix{<:Complex}, a::AbstractMatrix)
    r, c = size(a) .÷ 2
    return 0.5 * complex.(a[1:r, 1:c] + a[r+1:end, c+1:end], a[r+1:end, 1:c] - a[1:r, c+1:end])
end
function same_field(::AbstractMatrix{<:Complex}, p::Covariance)
    n = dimension(p) ÷ 2
    joined(x) = complex.(x[1:n, :], x[n+1:end, :])
    f = full_svd(joined(p.unknown))
    return propagate(Covariance(joined(p.root) / sqrt(2), f.U[:, 1:rank_of(f.S, 1e-10 * maximum(f.S; init = 0.0))]), eye(n))
end

"""The filter of one mode: one covariance, and one column of estimates for each repetition."""
mutable struct ModeFilter
    mean::Matrix
    covariance::Covariance
    parts::Int
    log_likelihood::Vector{Float64}
    history::Union{Nothing,Vector{NamedTuple}}
end
function predict_mode!(m::ModeFilter, f, q, c)
    m.history === nothing || push!(m.history, (mean = m.mean, covariance = m.covariance, matrix = f, offset = c, noise = q))
    m.mean = f * m.mean + c
    m.covariance = propagate(m.covariance, f) + q
end
"""The independent real numbers of the innovation, and the logarithm of the density."""
function update_mode!(m::ModeFilter, z, h)
    c = Conditioning(m.covariance, h, Covariance(eye(size(h, 1))))
    e = z - h * m.mean
    y = whiten(c, e, abs.(z) + abs.(h) * abs.(m.mean))
    constant = -m.parts * (0.5 * (c.rank + c.unknown_rank) * log(2pi) + c.log_volume)
    densities = [constant - 0.5 * sum(abs2, column) for column in eachcol(y)]
    m.mean = m.mean + shift(c, e, y)
    m.covariance = c.posterior
    m.log_likelihood = m.log_likelihood + densities
    return vec(eltype(y) <: Complex ? [real(y); imag(y)] : y), sum(densities)
end
state_of(m::ModeFilter) = (m.mean, m.covariance, m.log_likelihood)
restore!(m::ModeFilter, state) = ((m.mean, m.covariance, m.log_likelihood) = state)

"""
    SymmetricKalmanFilter(group, mean, covariance; keep_history = true, tolerance = 1e-9)

The [`LinearKalmanFilter`](@ref) of a system with a symmetry, as one small filter for each mode. [`predict!`](@ref), [`update!`](@ref),
[`estimate`](@ref) and [`smooth`](@ref) work in the same way. The properties `mean` and `covariance` belong to the whole state.

`group` is a [`SymmetryGroup`](@ref) or a [`ModeDecomposition`](@ref) that acts on the state by orthogonal matrices. The start, F and the process
noise must commute with it, and so must `H' R⁻¹ H` for each measurement. It is an error if they do not. The result is the one of the full filter.

The matrices are checked and split once. As long as the next step has the same matrices, only the small filters have to work.
"""
mutable struct SymmetricKalmanFilter
    system::SymmetricSystem
    log_likelihood::Float64
    mode_filters::Vector{ModeFilter}
    last_step::Any
    last_measurement::Any
end
function SymmetricKalmanFilter(group, mean::AbstractVector, p; keep_history::Bool = true, tolerance::Real = 1e-9)
    s = SymmetricSystem(group, tolerance)
    length(mean) == dimension(s) || throw(ArgumentError("the mean needs one number for each coordinate"))
    start = split_covariance(s, covariance(p, dimension(s)), "start")
    filters = [ModeFilter(z, q, k, zeros(size(z, 2)), keep_history ? NamedTuple[] : nothing) for (z, q, k) in zip(split_vector(s, mean), start, s.parts)]
    return SymmetricKalmanFilter(s, 0.0, filters, nothing, nothing)
end
function Base.getproperty(f::SymmetricKalmanFilter, name::Symbol)
    name === :mean && return joined_vector(f.system, [m.mean for m in f.mode_filters])
    name === :covariance && return joined_covariance(f.system, [m.covariance for m in f.mode_filters])
    name === :modes && return f.system.modes
    return getfield(f, name)
end
Base.propertynames(::SymmetricKalmanFilter) = (:mean, :covariance, :modes, :log_likelihood)
dimension(f::SymmetricKalmanFilter) = dimension(f.system)
estimate(f::SymmetricKalmanFilter) = Gaussian(f.mean, f.covariance)
"""The covariance of the [`mode_coordinates`](@ref) of each mode, complex if the mode is not of real type."""
mode_covariances(f::SymmetricKalmanFilter) = [m.covariance for m in f.mode_filters]
"""
Copies of the small filters of a [`SymmetricKalmanFilter`](@ref) in real coordinates, one [`LinearKalmanFilter`](@ref) for each repetition of each
mode. They have no history. [`real_bases`](@ref) of each mode has the coordinates.
"""
function small_filters(f::SymmetricKalmanFilter)
    result = LinearKalmanFilter[]
    for m in f.mode_filters
        p = Covariance(real_form(m.covariance.root), real_form(m.covariance.unknown))
        for (z, density) in zip(eachcol(m.mean), m.log_likelihood)
            small = LinearKalmanFilter(eltype(z) <: Complex ? [real(z); imag(z)] : z, p; keep_history = false)
            small.log_likelihood = density
            push!(result, small)
        end
    end
    return result
end

is_same(a, b) = a === b || a == b
is_same(a::Covariance, b::Covariance) = a === b || a.root == b.root && a.unknown == b.unknown
"""The last result if the inputs are the same as before. The inputs are copied, because the caller can change a matrix."""
reuse(create, last, inputs) = last !== nothing && all(is_same(a, b) for (a, b) in zip(inputs, last[1])) ? last :
    (map(x -> x isa AbstractArray ? copy(x) : x, inputs), create())

is_estimated(x) = x isa EstimatedNoise || x isa Covariance && !isempty(x.sources)
check_known(x) = is_estimated(x) && throw(ArgumentError("this filter needs known noises. LinearKalmanFilter can estimate them."))

function split_step!(f::SymmetricKalmanFilter, matrix, noise, noise_matrix)
    check_known(noise)
    f.last_step = reuse(f.last_step, (matrix, noise, noise_matrix)) do
        n = dimension(f)
        q = noise_matrix === nothing ? covariance(noise, n) : propagate(covariance(noise, size(noise_matrix, 2)), noise_matrix)
        (split_matrix(f.system, matrix, "the matrix F"), split_covariance(f.system, q, "noise"))
    end
    return f.last_step[2]
end
function split_measurement!(f::SymmetricKalmanFilter, h, noise)
    check_known(noise)
    f.last_measurement = reuse(() -> split_measurement(f.system, h, noise), f.last_measurement, (h, noise))
    return f.last_measurement[2]
end

function predict!(f::SymmetricKalmanFilter, matrix::AbstractMatrix, noise = nothing; offset = nothing, noise_matrix = nothing)
    parts, noises = split_step!(f, matrix, noise, noise_matrix)
    shifts = split_vector(f.system, offset === nothing ? zeros(dimension(f)) : Float64.(offset))
    for (m, b, q, c) in zip(f.mode_filters, parts, noises, shifts)
        predict_mode!(m, b, q, c)
    end
    return f
end

"""
    update!(filter::SymmetricKalmanFilter, measured, matrix, noise; offset = nothing, gate = nothing)

The measurement `z = H x + c + v`. The noise must not have exact directions, and no value can be missing.
"""
function update!(f::SymmetricKalmanFilter, measured::AbstractVector, matrix::AbstractMatrix, noise; offset = nothing, gate = nothing)
    any(isnan, measured) && throw(ArgumentError("a missing value breaks the symmetry"))
    size(matrix) == (length(measured), dimension(f)) || throw(ArgumentError("the matrix must fit the measured numbers and the state"))
    z = offset === nothing ? Float64.(measured) : measured - offset
    split = split_measurement!(f, matrix, noise)
    innovation, before = z - matrix * f.mean, state_of.(f.mode_filters)
    numbers, density = Vector{Float64}[], split.volume
    for (m, part) in zip(f.mode_filters, split.parts)
        isempty(part.matrix) && continue
        y, d = update_mode!(m, reduce(hcat, [t * z for t in part.turns]), part.matrix)
        push!(numbers, y)
        density += d
    end
    # The part of the measurement that says nothing about the state.
    y = split.rest * z
    push!(numbers, y)
    density -= 0.5 * (sum(abs2, y) + length(y) * log(2pi))
    result = UpdateResult(innovation, reduce(vcat, numbers), density)
    if is_outlier(result, gate)
        foreach(restore!, f.mode_filters, before)
        return rejected(result)
    end
    f.log_likelihood += density
    return result
end

function smooth(f::SymmetricKalmanFilter)
    any(m.history === nothing for m in f.mode_filters) && throw(ArgumentError("the filter was made without a history"))
    paths = [smooth_backward(m.history, (m.mean, m.covariance)) for m in f.mode_filters]
    return [Gaussian(joined_vector(f.system, [p[k][1] for p in paths]), joined_covariance(f.system, [p[k][2] for p in paths])) for k in eachindex(paths[1])]
end
