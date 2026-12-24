# Fast Fourier transforms of any length, so that the package needs no external library.

# In-place radix-2 transform; the length is a power of two. `sign` is -1 (forward) or 1 (backward, not normalized).
function radix2!(x::Vector{ComplexF64}, sign::Int)
    n = length(x)
    bits = trailing_zeros(n)
    for i in 0:n-1  # the input in the order of the reversed bits
        j = bits == 0 ? 0 : Int(bitreverse(UInt64(i)) >> (64 - bits))
        i < j && ((x[i+1], x[j+1]) = (x[j+1], x[i+1]))
    end
    twiddles = [cispi(sign * 2k / n) for k in 0:n÷2-1]
    half = 1
    while half < n
        stride = n ÷ 2half
        for start in 1:2half:n, k in 0:half-1
            a, b = x[start+k], x[start+k+half] * twiddles[k*stride+1]
            x[start+k], x[start+k+half] = a + b, a - b
        end
        half *= 2
    end
    return x
end

# Bluestein's algorithm writes a transform of any length n as a convolution of a power-of-two length.
function bluestein(x::Vector{ComplexF64}, sign::Int)
    n = length(x)
    chirp = [cispi(sign * mod(k * k, 2n) / n) for k in 0:n-1]
    m = nextpow(2, 2n - 1)
    a, b = zeros(ComplexF64, m), zeros(ComplexF64, m)
    a[1:n] = x .* chirp
    b[1:n] = conj.(chirp)
    b[m-n+2:m] = conj.(chirp[n:-1:2])
    c = radix2!(radix2!(a, -1) .* radix2!(b, -1), 1)
    return c[1:n] .* chirp ./ m
end

function transform(x, sign::Int)
    y = Vector{ComplexF64}(x)
    return length(y) <= 1 ? y : ispow2(length(y)) ? radix2!(y, sign) : bluestein(y, sign)
end

"""The discrete Fourier transform `Σ_t x_t exp(−2πi q t / n)` of a vector of any length."""
fft(x) = transform(x, -1)
"""The inverse of [`fft`](@ref)."""
ifft(x) = transform(x, 1) ./ max(1, length(x))

"""The frequencies of an [`fft`](@ref) of n samples with the spacing d: 0, 1, …, −1 divided by `n d`."""
fft_frequencies(n::Integer, d::Real) = [(q < cld(n, 2) ? q : q - n) / (n * d) for q in 0:n-1]
