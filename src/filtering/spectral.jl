# Filters as functions of the frequency: Wiener filters, and the responses of steady Kalman filters and smoothers.

"""
    WienerFilter

The best linear filter for a periodic signal in noise, if both have known spectra, from [`wiener_filter`](@ref).

- `operator`: the filter as a [`ConvolutionOperator`](@ref). It has the symmetry that both spectra have.
- `error_spectrum`: the spectrum of the error, a `T × N × N` array.

See also [`error_covariance`](@ref).
"""
struct WienerFilter
    operator::ConvolutionOperator
    error_spectrum::Array{ComplexF64,3}
end
"""The covariance of the error at one time."""
error_covariance(w::WienerFilter) = real(dropdims(sum(w.error_spectrum; dims = 1); dims = 1)) / size(w.error_spectrum, 1)

function checked_spectrum(spectrum::AbstractArray{<:Number,3})
    s = Array{ComplexF64}(spectrum)
    size(s, 2) == size(s, 3) || throw(DimensionMismatch("a spectrum needs the size T × N × N"))
    limit = 1e-9 * maximum(abs, s; init = 0.0)
    mirror = conj(s[[mod(-m, size(s, 1)) + 1 for m in 0:size(s, 1)-1], :, :])
    (maximum(abs, s - conj(permutedims(s, (1, 3, 2))); init = 0.0) > limit || maximum(abs, s - mirror; init = 0.0) > limit) &&
        throw(ArgumentError("the spectrum of a real signal is Hermitian, and it is conjugate at −m"))
    return 0.5 * (s + mirror)
end

"""
    wiener_filter(signal_spectrum, noise_spectrum)

The filter `S (S + N)⁻¹` for each frequency, which gives the least mean squared error for the signal, as a [`WienerFilter`](@ref).

The spectra are `T × N × N` arrays. The entry m + 1 is the DFT `Σ R(s) e^{−2πi m s / T}` of the covariance `R(s) = E[x(t + s) x(t)']`. For a balanced
signal, the filter multiplies each cell (sequence, harmonic) by one number between 0 and 1.
"""
function wiener_filter(signal_spectrum::AbstractArray{<:Number,3}, noise_spectrum::AbstractArray{<:Number,3})
    s, n = checked_spectrum(signal_spectrum), checked_spectrum(noise_spectrum)
    size(s) == size(n) || throw(DimensionMismatch("the spectra need the same size"))
    w = stack((a = s[m, :, :]; a * hermitian_pseudoinverse(a + n[m, :, :])) for m in axes(s, 1); dims = 1)
    errors = stack(s[m, :, :] - w[m, :, :] * s[m, :, :] for m in axes(s, 1); dims = 1)
    return WienerFilter(ConvolutionOperator(real(mapslices(ifft, w; dims = 1))), errors)
end
function hermitian_pseudoinverse(a)
    f = eigen(Hermitian(a))
    limit = 1e-13 * maximum(abs, f.values; init = 0.0)
    return f.vectors .* [abs(v) > limit ? 1 / v : 0.0 for v in f.values]' * f.vectors'
end

"""
    state_space_spectrum(matrix, noise, T, measurement_matrix = I)

The spectrum of the signal `H x` of a stable system `x' = F x + w` at the frequencies m / T, a `T × N × N` array.
"""
function state_space_spectrum(f::AbstractMatrix, noise, period::Integer, h::AbstractMatrix = eye(size(f, 1)))
    root = covariance(noise, size(f, 1)).root
    return stack((a = h * ((I - cispi(-2m / period) * f) \ root); a * a') for m in 0:period-1; dims = 1)
end

"""
    SteadyResponse(step::FilterStep)

The transfer matrices of a filter in its steady state: [`filter_response`](@ref), [`prediction_response`](@ref) and [`smoother_response`](@ref).

The frequencies are angles in radians for each step. The input is the measurement z, and the output is the state.
"""
struct SteadyResponse
    step::FilterStep
    steady::SteadyState
    function SteadyResponse(step::FilterStep)
        steady = steady_state(step)
        steady.is_stable || throw(ArgumentError("the filter has no stable steady state"))
        return new(step, steady)
    end
end
"""From z to the estimate that uses the measurements up to the same time, for one angle."""
function filter_response(r::SteadyResponse, a::Real)
    k = r.steady.gain
    return (I - cis(-a) * (I - k * r.step.measurement_matrix) * r.step.matrix) \ complex(k)
end
"""From z to the estimate of the state that uses the measurements before its time, for one angle."""
prediction_response(r::SteadyResponse, a::Real) = cis(-a) * r.step.matrix * filter_response(r, a)
"""From z to the estimate that uses all measurements before and after, for one angle. For a stable F it is the Wiener filter."""
function smoother_response(r::SteadyResponse, a::Real)
    g = gain(Conditioning(r.steady.estimate, r.step.matrix, r.step.noise))
    return (I - cis(a) * g) \ ((I - g * r.step.matrix) * filter_response(r, a))
end
"""
    mode_blocks(steady_response, response, modes)

The blocks of `T H`, the response of the estimate to the true state, for each mode of a symmetry of the system.

`response` is a result of [`filter_response`](@ref), [`prediction_response`](@ref) or [`smoother_response`](@ref). The block of a mode maps its
[`mode_coordinates`](@ref) of the oscillating state to the ones of the estimate. Positive and negative frequencies together describe a complex mode, as
positive and negative sequences do.
"""
function mode_blocks(r::SteadyResponse, response::AbstractMatrix, modes::ModeDecomposition)
    t = response * r.step.measurement_matrix
    return [block(m, real(t)) + im * block(m, imag(t)) for m in modes]
end
