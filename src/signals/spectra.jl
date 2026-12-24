# Planes and Fourier transforms of vector-valued signals.

"""
    canonical_planes(n)

The totally orthogonal coordinate planes `(e₁, e₂), (e₃, e₄), …` of ℝⁿ as a `⌈n/2⌉ × 2 × n` array. For odd n the last entry is the line `(e_n, 0)`.
"""
function canonical_planes(n::Integer)
    n >= 1 || throw(ArgumentError("The dimension must be positive."))
    planes = zeros((n + 1) ÷ 2, 2, n)
    for i in 1:n
        planes[(i+1)÷2, 2-i%2, i] = 1.0
    end
    return planes
end

"""
    invariant_planes(b::Bivector) -> (planes, rates)

The invariant planes and the rates of a Euclidean bivector. A signal `x(t) = exp(t L) x₀` with the isometry generator L of the bivector rotates in the
plane `(u, w)` number p at the rate `rates[p]` from w towards u, so its planar spectrum in this plane has one line, at `ω = −rates[p]`.
"""
function invariant_planes(b::Bivector{<:IdentityMetricSpace})
    blades = decompose_to_blades(b)
    planes = zeros(length(blades), 2, dimensions(b))
    for (p, blade) in enumerate(blades)
        planes[p, :, :] = basis_matrix(blade)'
    end
    return planes, Float64[weight(blade) for blade in blades]
end

function check_planes(planes, n::Integer)
    planes === nothing && return canonical_planes(n)
    size(planes)[2:end] == (2, n) || throw(DimensionMismatch("The planes must be a P × 2 × $n array of pairs (u, w)."))
    for p in axes(planes, 1)
        u, w = planes[p, 1, :], planes[p, 2, :]
        abs(dot(u, u) - 1) <= 1e-9 && abs(dot(u, w)) <= 1e-9 && (iszero(w) || abs(dot(w, w) - 1) <= 1e-9) ||
            throw(ArgumentError("The plane $p is not an orthonormal pair (u, w); w may be zero for a line."))
    end
    return Array{Float64,3}(planes)
end

"""
    planar_components(x, planes = nothing)

The complex components `z_p(t_k) = x_k·u_p + i x_k·w_p` as a `P × T` matrix. The default planes are the [`canonical_planes`](@ref).
"""
function planar_components(x, planes = nothing)
    a = check_signal(x)
    q = check_planes(planes, size(a, 2))
    return complex.(q[:, 1, :] * a', q[:, 2, :] * a')
end

"""
    planar_spectra(x, dt, t0, ω, planes = nothing)

The spectra `X_p(ω) = Σ_k z_p(t_k) exp(−iω t_k) Δt` at any frequencies, as a `P × W` matrix. With the canonical planes this is equation 5.19 of Dalal. See
[`planar_spectra_dft`](@ref) for the frequencies of the discrete Fourier transform.
"""
function planar_spectra(x, dt::Real, t0::Real, ω, planes = nothing)
    z, d = planar_components(x, planes), check_step(dt)
    all(isfinite, ω) && isfinite(t0) || throw(ArgumentError("The frequencies and t0 must be finite."))
    out = zeros(ComplexF64, size(z, 1), length(ω))
    for (q, w) in enumerate(ω), k in axes(z, 2)
        out[:, q] .+= view(z, :, k) .* cis(-w * (t0 + d * (k - 1)))
    end
    return out .* d
end

"""
    planar_spectra_dft(x, dt, t0 = 0, planes = nothing) -> (ω, spectra)

The spectra of [`planar_spectra`](@ref) at the frequencies `2π q / (T Δt)` of the discrete Fourier transform, by a fast transform. The frequencies
have the usual order: 0, the positive ones, the negative ones.
"""
function planar_spectra_dft(x, dt::Real, t0::Real = 0.0, planes = nothing)
    z, d = planar_components(x, planes), check_step(dt)
    ω = 2pi .* fft_frequencies(size(z, 2), d)
    spectra = similar(z)
    for p in axes(z, 1)
        spectra[p, :] = fft(z[p, :]) .* d .* cis.(-ω .* t0)
    end
    return ω, spectra
end

"""
    planar_inverse_dft(spectra, dt, t0 = 0; planes = nothing, n = nothing)

The inverse of [`planar_spectra_dft`](@ref): `x_k = Σ_p (u_p Re z_p(t_k) + w_p Im z_p(t_k))`. It is exact if the planes are orthonormal and span ℝⁿ. n is needed
if no planes are given. The imaginary part of a line is discarded.
"""
function planar_inverse_dft(spectra::AbstractMatrix, dt::Real, t0::Real = 0.0; planes = nothing, n::Union{Nothing,Integer} = nothing)
    planes === nothing && n === nothing && throw(ArgumentError("Give the dimension n if you use the canonical planes."))
    q = check_planes(planes, planes === nothing ? n : size(planes, 3))
    size(q, 1) == size(spectra, 1) || throw(DimensionMismatch("The spectra and the planes disagree on the number of planes."))
    d = check_step(dt)
    ω = 2pi .* fft_frequencies(size(spectra, 2), d)
    z = reduce(hcat, [ifft(spectra[p, :] .* cis.(ω .* t0) ./ d) for p in axes(spectra, 1)])
    return real(z) * q[:, 1, :] + imag(z) * q[:, 2, :]
end

"""
    sandwich_fourier_transform(x, dt, t0, plane, ω)

The sandwich Fourier transform of Dalal (his equation 5.1) `Σ_k exp(j ω t_k/2) x_k exp(−j ω t_k/2) Δt` in the plane `j = u ∧ w`, as a `W × n` matrix of vectors.
`plane` is the 2 × n matrix with the rows u and w. The sandwich rotates the part in the plane by `−ω t` and leaves the rest fixed.
"""
function sandwich_fourier_transform(x, dt::Real, t0::Real, plane, ω)
    a = check_signal(x)
    q = check_planes(reshape(Matrix{Float64}(plane), 1, 2, :), size(a, 2))
    u, w = q[1, 1, :], q[1, 2, :]
    iszero(w) && throw(ArgumentError("The sandwich transform needs a plane, so w must be a unit vector."))
    z = planar_spectra(a, dt, t0, ω, q)[1, :]
    rest = a - (a * u) * u' - (a * w) * w'
    return real(z) * u' + imag(z) * w' .+ check_step(dt) .* sum(rest; dims = 1)
end
