# Time-frequency analysis of vector signals.
#
# A map that is applied to every channel in the same way commutes with every matrix on the channels (Theorem 14). So symmetrical components can be
# taken before or after windowing. The polarization of the analytic signal gives the ellipse at every instant (Theorem 15).

"""
    ChannelUniformAnalysis(name, T, map)

A linear map that is applied to every channel of a `T × N` signal. `map` takes and returns a matrix and acts on its columns. Use it as a function:
`W(x)`. See [`stft`](@ref) and [`analytic_analysis`](@ref).
"""
struct ChannelUniformAnalysis{F}
    name::String
    input_length::Int
    map::F
end
Base.show(io::IO, w::ChannelUniformAnalysis) = print(io, "ChannelUniformAnalysis(\"", w.name, "\")")
function (w::ChannelUniformAnalysis)(x::AbstractVecOrMat{<:Number})
    size(x, 1) == w.input_length || throw(DimensionMismatch("Expected $(w.input_length) samples."))
    return x isa AbstractVector ? vec(w.map(reshape(x, :, 1))) : w.map(x)
end

"""The largest entry of `W(g x) − g W(x)` for a matrix g on the channels. It is zero up to rounding."""
commutation_defect(w::ChannelUniformAnalysis, g::AbstractMatrix{<:Number}, x::AbstractMatrix{<:Number}) =
    maximum(abs, w(x * transpose(g)) - w(x) * transpose(g))

"""
    stft(window, hop, T; circular = true)

The short-time Fourier transform with unitary transforms of the windowed frames. The coefficient of the frame f and the bin m (both from 0) is in the
row `f L + m + 1`. With `circular` the frames wrap around the end of the signal; otherwise only the frames that fit are used.
"""
function stft(window::AbstractVector{<:Real}, hop::Integer, period::Integer; circular::Bool = true)
    size_w = length(window)
    hop >= 1 && size_w <= period || throw(ArgumentError("The hop must be at least 1 and the window must not be longer than the signal."))
    starts = hop * (0:(circular ? period ÷ hop : (period - size_w) ÷ hop + 1)-1)
    transform(x) = reduce(vcat, [dft(window .* x[[mod(s + i, period) + 1 for i in 0:size_w-1], :]) for s in starts])
    return ChannelUniformAnalysis("STFT (L = $size_w, hop $hop$(circular ? ", circular" : ""))", Int(period), transform)
end

"""The map to the analytic signal, see [`analytic_signal`](@ref), as a [`ChannelUniformAnalysis`](@ref)."""
analytic_analysis(period::Integer) = ChannelUniformAnalysis("analytic map", Int(period), analytic_signal)

"""
    circular_stft_frame_bounds(window, hop, T) -> (A, B)

The numbers with `A|x|² ≤ |STFT x|² ≤ B|x|²`. They are equal for a periodic Hann window with the hop L/4.
"""
function circular_stft_frame_bounds(window::AbstractVector{<:Real}, hop::Integer, period::Integer)
    total = zeros(period)
    for s in 0:hop:period-hop, i in eachindex(window)
        total[mod(s + i - 1, period)+1] += window[i]^2
    end
    return extrema(total)
end

"""The periodic Hann window `sin²(πn/L)`."""
periodic_hann(n::Integer) = [sinpi(i / n)^2 for i in 0:n-1]

"""The projectors `s_k s_kᴴ` on the n sequences, a vector of matrices."""
sequence_projectors(n::Integer) = [s * s' for s in eachcol(SequenceTransform(n).matrix)]

"""
    piece_energies(analysis, projectors)

The energy of every piece (row) in every coefficient (column) of a transform with the channels as columns.
"""
piece_energies(analysis::AbstractMatrix{<:Number}, projectors) =
    [sum(abs2, p * c) for p in projectors, c in eachcol(transpose(analysis))]

# ------------------------------------------------------------------------------------------- instantaneous polarization

"""
    analytic_signal(x)

The signal `x + i H x` with the Hilbert transform H along time. The constant part and the Nyquist frequency are kept once, so its real part is x.
"""
function analytic_signal(x::AbstractVecOrMat{<:Real})
    return along_time(x) do c
        t = length(c)
        ifft([m == 0 || 2m == t ? 1.0 : 2m < t ? 2.0 : 0.0 for m in 0:t-1] .* fft(c))
    end
end

"""The [`polarization`](@ref) of the analytic signal at the sample with the index t."""
instantaneous_polarization(z::AbstractMatrix{<:Number}, t::Integer) = polarization(z[t, :])

ellipse_products(w) = (sum(abs2, real(w)), sum(abs2, imag(w)), dot(real(w), imag(w)))

"""
    semi_axes(w)

The semi-axes `(major, minor)` of the ellipse `Re(w exp(iφ))` of a complex vector.
"""
function semi_axes(w::AbstractVector{<:Number})
    aa, bb, ab = ellipse_products(w)
    major = sqrt((aa + bb) / 2 + hypot((aa - bb) / 2, ab))
    # The product of the semi-axes is the area √(aa bb − ab²), so the minor axis needs no difference with cancellation.
    return major, major > 0 ? sqrt(max(aa * bb - ab^2, 0.0)) / major : 0.0
end

"""The unit vector of the major axis of the ellipse `Re(w exp(iφ))`, up to the sign."""
function major_axis(w::AbstractVector{<:Number})
    aa, bb, ab = ellipse_products(w)
    s, c = sincos(atan(2ab, aa - bb) / 2)
    axis = c * real(w) + s * imag(w)
    return iszero(axis) ? axis : normalize(axis)
end

"""The sequence components of every sample of a `T × n` analytic signal, a `T × n` matrix."""
instantaneous_symmetrical_components(z::AbstractMatrix{<:Number}) = permutedims(analyze(SequenceTransform(size(z, 2)), permutedims(z)))

"""
    major_axis_turns(z, p, q; step = 4)

The number of turns of the major axis over the record of a `T × n` analytic signal, in the oriented plane (p, q), from the slope of a fitted line.
"""
function major_axis_turns(z::AbstractMatrix{<:Number}, p::AbstractVector{<:Real}, q::AbstractVector{<:Real}; step::Integer = 4)
    times = 0:step:size(z, 1)-1
    # The axis has no sign, so the doubled angle is followed without jumps.
    angles = [(axis = major_axis(z[t+1, :]); 2atan(dot(axis, q), dot(axis, p))) for t in times]
    for i in 2:length(angles)
        angles[i] -= 2π * round((angles[i] - angles[i-1]) / 2π)
    end
    slope = ([times ones(length(times))] \ angles)[1]
    return slope / 2 * size(z, 1) / 2π
end
