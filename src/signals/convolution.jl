# Convolution of vector-valued signals.

# Above T·L = this value the automatic method uses fast Fourier transforms.
const FFT_CROSSOVER = 4096

function choose_method(method::Symbol, t::Integer, l::Integer)
    method in (:auto, :direct, :fft) || throw(ArgumentError("method must be :auto, :direct or :fft."))
    method === :auto || return method
    return min(t, l) > 32 && t * l > FFT_CROSSOVER ? :fft : :direct
end

"""
    matrix_sequence_convolve(S, h, dt = 1, method = :auto)

The causal convolution `y_k = Δt Σ_j S_j h_{k−j}` of a sequence of matrices with a sequence of vectors. S is a `T × n × n` array, for example of
[`polar_similarity_matrices`](@ref), and h an `L × n` matrix sampled from t = 0. The output has T rows.

`:fft` evaluates the n² scalar convolutions with fast Fourier transforms, `:direct` sums the terms, and `:auto` chooses `:fft` for long
sequences.
"""
function matrix_sequence_convolve(s::AbstractArray{<:Real,3}, h, dt::Real = 1.0, method::Symbol = :auto)
    count, n, m = size(s)
    n == m || throw(DimensionMismatch("S must be a T × n × n array."))
    hs, d = check_signal(h, n, "h"), check_step(dt)
    all(isfinite, s) || throw(ArgumentError("S contains NaN or infinity."))
    y = zeros(count, n)
    count == 0 && return y
    len = size(hs, 1)
    if choose_method(method, count, len) === :direct
        for j in 1:min(len, count), k in j:count, b in 1:n, a in 1:n
            y[k, a] += s[k-j+1, a, b] * hs[j, b]
        end
        return y .* d
    end
    p = nextpow(2, count + len - 1)
    padded(x) = fft([x; zeros(p - length(x))])
    spectra = [padded(hs[:, b]) for b in 1:n]
    for a in 1:n
        y[:, a] = real(ifft(sum(padded(s[:, a, b]) .* spectra[b] for b in 1:n)))[1:count]
    end
    return y .* d
end

"""
The result of [`vv_convolve`](@ref): the output `y` (T × n), the numbers of samples of x that are zero (`zero_count`) or antipodal
(`antipodal_count`), and the `method` that was used.
"""
struct VVConvolution
    y::Matrix{Float64}
    zero_count::Int
    antipodal_count::Int
    method::Symbol
end

"""
    vv_convolve(x, h, dt = 1, reference = 1; method = :auto, antipodal = :skip, …)

The VV convolution of Dalal (his equation 4.29f) `y_k = Δt Σ_j |x_j| R_{x_j}(h_{k−j})` on the uniform grid of x. x is a `T × n` signal, and the impulse
response h an `L × n` matrix sampled from t = 0. `:direct` costs O(T L n) and `:fft` O(n² (T + L) log(T + L)). Returns a [`VVConvolution`](@ref).
"""
function vv_convolve(x, h, dt::Real = 1.0, reference::Integer = 1; method::Symbol = :auto, antipodal = :skip, kwargs...)
    p = as_polar(x, reference; kwargs...)
    n, count = dimensions(p), length(p)
    hs, d = check_signal(h, n, "h"), check_step(dt)
    zeros_, opposite = Base.count(==(POLAR_ZERO), p.status), Base.count(==(POLAR_ANTIPODAL), p.status)
    if choose_method(method, count, size(hs, 1)) === :fft
        y = matrix_sequence_convolve(polar_similarity_matrices(p; antipodal), hs, d, :fft)
        return VVConvolution(y, zeros_, opposite, :fft)
    end
    c, s, b, active = resolve_antipodal(p, antipodal)
    y = zeros(count, n)
    for j in findall(active), i in 1:min(size(hs, 1), count - j + 1)
        y[j+i-1, :] .+= p.magnitudes[j] .* rotate_polar(hs[i, :], p.reference, c[j], s[j], view(b, j, :))
    end
    return VVConvolution(y .* d, zeros_, opposite, :direct)
end

"""
    vv_convolve_at(x, h, dt, indices, reference = 1; antipodal = :skip, …)

The rows of [`vv_convolve`](@ref) at the given indices only, by direct sums.
"""
function vv_convolve_at(x, h, dt::Real, indices, reference::Integer = 1; kwargs...)
    a = check_signal(x)
    hs, d = check_signal(h, size(a, 2), "h"), check_step(dt)
    out = zeros(length(indices), size(a, 2))
    for (q, k) in enumerate(indices)
        1 <= k <= size(a, 1) || throw(ArgumentError("The output index $k is not in 1:$(size(a, 1))."))
        js = max(1, k - size(hs, 1) + 1):k
        out[q, :] = d .* sum(scale_rotate_batch(a[js, :], hs[k.-js.+1, :], reference; kwargs...); dims = 1)
    end
    return out
end
