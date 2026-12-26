# Filters for systems that are constant in a turning frame.

"""
    frame_rotation(angle, copies = 1)

The rotation of `[real(z); imag(z)]` by `e^{iφ}` for `copies` complex numbers, such as space vectors in a dq frame.
"""
frame_rotation(a::Real, copies::Integer = 1) = realify(Matrix(cis(a) * eye(copies)))
"""The matrix of the multiplication by i on `[real(z); imag(z)]`."""
complex_structure(copies::Integer = 1) = quarter_turn_matrix(copies)

"""
    RotatingFrameFilter(mean, covariance, matrix, noise, measurement_matrix, measurement_noise, rotation, measurement_rotation;
                        uses_steady_gain = false, keep_history = true)

A Kalman filter for a system whose matrices are constant in a frame that turns by the same rotation in each step.

In the frame, `x' = F x + c + w` and `z = H x + v` with constant matrices. The state in the frame that stands still is `Tᵏ x` and the measurement is
`Tₘᵏ z` in the step k. `rotation` and `measurement_rotation` are the orthogonal matrices T and Tₘ, for example from [`frame_rotation`](@ref). The
filter works in the frame, so it needs no matrices that depend on time, and it has a steady state even if the system seen from outside has none.

With `uses_steady_gain` the filter has the gain of the steady state from the beginning. Then only the mean changes, which is as cheap as a fixed
controller, but the start is not optimal.

Use `predict!(filter; offset)` and `update!(filter, measured; gate)`. [`estimate`](@ref) and [`smooth`](@ref) give the results in the frame that
stands still, and [`frame_estimate`](@ref) in the turning frame.
"""
mutable struct RotatingFrameFilter
    step::FilterStep
    rotation::Matrix{Float64}
    measurement_rotation::Matrix{Float64}
    turn::Matrix{Float64}
    measurement_turn::Matrix{Float64}
    path::Union{Nothing,Vector{Matrix{Float64}}}
    count::Int
    steady::Union{Nothing,SteadyState}
    filter::LinearKalmanFilter
end
function RotatingFrameFilter(mean::AbstractVector, p, f, q, h, r, rotation::AbstractMatrix, measurement_rotation::AbstractMatrix;
    uses_steady_gain::Bool = false, keep_history::Bool = true)
    any(is_estimated, (q, r)) && throw(ArgumentError("this filter needs known noises"))
    step = FilterStep(f, q, h, r)
    n, m = dimension(step), size(step.measurement_matrix, 1)
    all(size(t) == (k, k) && maximum(abs, t * t' - I; init = 0.0) <= 1e-12 for (t, k) in ((rotation, n), (measurement_rotation, m))) ||
        throw(ArgumentError("a rotation must be an orthogonal matrix with the size of the state or of the measurement"))
    steady = uses_steady_gain ? steady_state(step) : nothing
    steady === nothing || steady.is_stable || throw(ArgumentError("the filter has no stable steady state"))
    path = keep_history && !uses_steady_gain ? [eye(n)] : nothing
    small = LinearKalmanFilter(mean, steady === nothing ? p : steady.estimate; keep_history = path !== nothing)
    return RotatingFrameFilter(step, rotation, measurement_rotation, eye(n), eye(m), path, 0, steady, small)
end
"""The covariances and the gain after a long time, in the frame."""
steady_state(k::RotatingFrameFilter) = steady_state(k.step)
Base.getproperty(k::RotatingFrameFilter, name::Symbol) = name === :log_likelihood ? getfield(k, :filter).log_likelihood : getfield(k, name)

"""
    predict!(filter::RotatingFrameFilter; offset = nothing)

One step in time. `offset` is the vector c in the frame, for example a known input.
"""
function predict!(k::RotatingFrameFilter; offset = nothing)
    s, f = k.step, k.filter
    if k.steady === nothing
        predict!(f, s.matrix, s.noise; offset)
    else
        f.mean = s.matrix * f.mean + (offset === nothing ? zeros(dimension(s)) : offset)
        f.covariance = k.steady.prediction
    end
    k.count += 1
    k.turn, k.measurement_turn = k.rotation * k.turn, k.measurement_rotation * k.measurement_turn
    if k.count % 64 == 0
        # One Newton step removes the rounding errors that would make the products lose their orthogonality.
        k.turn, k.measurement_turn = (1.5 * t - 0.5 * t * t' * t for t in (k.turn, k.measurement_turn))
    end
    k.path === nothing || push!(k.path, k.turn)
    return k
end

"""
    update!(filter::RotatingFrameFilter, measured; gate = nothing, loss = nothing)

Uses a measurement in the frame that stands still. With a steady gain, no values can be missing. The innovation of the result belongs to the turning
frame. A robust `loss` gives all values a common weight. It changes the gain, so a filter with a steady gain has none.
"""
function update!(k::RotatingFrameFilter, measured::AbstractVector; gate = nothing, loss = nothing)
    loss === nothing || k.steady === nothing || throw(ArgumentError("a filter with a steady gain has no robust update"))
    s, f, present = k.step, k.filter, .!isnan.(measured)
    if !all(present)
        k.steady === nothing || throw(ArgumentError("a filter with a steady gain needs all values"))
        # The numbers that are present are combinations of the numbers in the frame.
        rows = k.measurement_turn[present, :]
        return update!(f, measured[present], rows * s.measurement_matrix, propagate(s.measurement_noise, rows); gate, loss)
    end
    k.steady === nothing || (f.covariance = k.steady.prediction)
    result = update!(f, k.measurement_turn' * measured, s.measurement_matrix, s.measurement_noise; gate, loss)
    k.steady === nothing || (f.covariance = result.is_accepted ? k.steady.estimate : k.steady.prediction)
    return result
end
turned(g::Gaussian, t) = Gaussian(t * g.mean, Covariance(t * g.covariance.root, t * g.covariance.unknown))
"""The estimate in the turning frame."""
frame_estimate(k::RotatingFrameFilter) = estimate(k.filter)
"""The rotation from the turning frame to the one that stands still, at the present step."""
frame(k::RotatingFrameFilter) = copy(k.turn)
estimate(k::RotatingFrameFilter) = turned(estimate(k.filter), k.turn)
"""
    smooth(filter::RotatingFrameFilter; in_frame = false)

The estimates at the start and after each step in time, given all measurements up to now.
"""
function smooth(k::RotatingFrameFilter; in_frame::Bool = false)
    k.path === nothing && throw(ArgumentError("the filter was made without a history"))
    path = smooth(k.filter)
    return in_frame ? path : [turned(g, t) for (g, t) in zip(path, k.path)]
end

"""
    mirror_parts(covariance, structure = complex_structure(n))

The complex-linear part and the mirror part of a covariance in a turning frame (Theorem 5).

`structure` is the matrix of the multiplication by i. If the frame turns by `e^{iφ}` in each step, the first part is the mean covariance in the frame
that stands still. The mirror part turns there twice as fast as the frame. It is zero if a complex filter is enough.
"""
mirror_parts(p::AbstractMatrix, j::AbstractMatrix = complex_structure(size(p, 1) ÷ 2)) = (complex_linear_part(p, j), conjugate_linear_part(p, j))
mirror_parts(p::Covariance, j...) = mirror_parts(covariance_matrix(p), j...)
