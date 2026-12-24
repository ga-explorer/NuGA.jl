# Polarization: every Fourier coefficient of a vector signal is a pair of circles that turn in opposite senses.
#
# With an oriented orthonormal basis (p, q) of the plane of z and e± = (p ± iq)/√2, z = α e₊ + β e₋ (Theorem 6). The curves Re(α e₊ exp(iθ)) and
# Re(β e₋ exp(iθ)) are circles with the radii |α|/√2 and |β|/√2, and the ellipse Re(z exp(iθ)) has the semi-axes (|α| ± |β|)/√2.

"""
    is_isotropic(w; tolerance = 1e-12)

True if `Σ wᵢ² = 0` (without conjugation), that is, if `Re(w exp(iθ))` is a circle.
"""
is_isotropic(w::AbstractVector{<:Number}; tolerance::Real = 1e-12) = abs(sum(x -> x^2, w)) <= tolerance * max(sum(abs2, w), nextfloat(0.0))

"""The sum of the squares of a balanced set s_k: 1 if 2k is a multiple of n, and 0 otherwise (Theorem 10)."""
sequence_self_product(n::Integer, k::Integer) = sum(unit_root(n, 2k * i) for i in 0:n-1) / n

"""The largest minus the smallest length of `Re(w exp(iθ))` over equally spaced angles. It is zero for a circle."""
function radius_spread(w::AbstractVector{<:Number}, samples::Integer = 721)
    low, high = extrema(norm(real(unit_root(samples, i) * w)) for i in 0:samples-1)
    return high - low
end

"""
    CircularComponent

One of the two circles of a coefficient: `coefficient · e₊` or `coefficient · e₋` in the oriented plane (p, q).
"""
struct CircularComponent
    coefficient::ComplexF64
    is_plus::Bool
    p::Vector{Float64}
    q::Vector{Float64}
end

"""The unit vector `e₊ = (p + iq)/√2` or `e₋ = (p − iq)/√2` of a component."""
isotropic_vector(c::CircularComponent) = (c.p + (c.is_plus ? im : -im) * c.q) / sqrt(2)

"""
    phasor(component)

The complex vector of a component.
"""
phasor(c::CircularComponent) = c.coefficient * isotropic_vector(c)

"""The radius of the circle of a component."""
circle_radius(c::CircularComponent) = abs(c.coefficient) / sqrt(2)

"""The sense of rotation: +1 from p to q (for e₋), and −1 from p to −q (for e₊)."""
rotation_sense(c::CircularComponent) = c.is_plus ? -1 : 1

"""The point `Re(c e± exp(iθ))` of the circle."""
evaluate(c::CircularComponent, θ::Real) = real(phasor(c) * cis(θ))

"""
    PolarizationResult

The two circles `plus` and `minus` of a coefficient, whether the ellipse is a line (`is_linear`), and the part of the coefficient outside the plane
(`out_of_plane_residual`), which is zero in the coefficient's own plane.
"""
struct PolarizationResult
    plus::CircularComponent
    minus::CircularComponent
    is_linear::Bool
    out_of_plane_residual::Float64
end

"""The larger semi-axis of the ellipse."""
semi_major(r::PolarizationResult) = (abs(r.plus.coefficient) + abs(r.minus.coefficient)) / sqrt(2)
"""The smaller semi-axis of the ellipse."""
semi_minor(r::PolarizationResult) = abs(abs(r.plus.coefficient) - abs(r.minus.coefficient)) / sqrt(2)

"""
    energy(result)

The sum of the squared coefficients of a [`PolarizationResult`](@ref), or the energy `|x|²` of a [`PolarizedHarmonicSpectrum`](@ref).
"""
energy(r::PolarizationResult) = abs2(r.plus.coefficient) + abs2(r.minus.coefficient)

"""
    reconstruct(result)

The coefficient of a [`PolarizationResult`](@ref), or the signal of a [`PolarizedHarmonicSpectrum`](@ref).
"""
reconstruct(r::PolarizationResult) = phasor(r.plus) + phasor(r.minus)

"""
    polarization(z)
    polarization(z, p, q)

The circles of a complex vector as a [`PolarizationResult`](@ref). The first form uses the plane of `real(z)` and `imag(z)`, oriented from the
first to the second; it is exact but not linear in z. The second form uses a given oriented orthonormal pair (p, q) and is linear in z.
"""
function polarization(z::AbstractVector{<:Number}, p::AbstractVector{<:Real}, q::AbstractVector{<:Real}; is_linear = nothing)
    length(z) == length(p) == length(q) || throw(DimensionMismatch("The vectors must have the same length."))
    component(plus) = (e = isotropic_vector(CircularComponent(1, plus, p, q)); CircularComponent(dot(e, z), plus, p, q))
    plus, minus = component(true), component(false)
    a, b = real(z), imag(z)
    area = sqrt(max(0.0, dot(a, a) * dot(b, b) - dot(a, b)^2))
    line = area <= 1e-12 * max(1.0, dot(a, a) + dot(b, b))
    return PolarizationResult(plus, minus, something(is_linear, line), norm(z - phasor(plus) - phasor(minus)))
end
function polarization(z::AbstractVector{<:Number}; tolerance::Real = 1e-12)
    n = length(z)
    n >= 2 || throw(DimensionMismatch("Polarization needs at least two channels."))
    a, b = real(z), imag(z)
    scale = max(norm(a), norm(b))
    scale == 0 && return polarization(z, eye(n)[:, 1], eye(n)[:, 2]; is_linear = true)
    lead, other = norm(a) >= tolerance * scale ? (a, b) : (b, a)
    p = normalize(float(lead))
    r = other - dot(p, other) * p
    line = norm(r) <= tolerance * scale
    if line
        # Any plane through p works. Start from the axis with the largest angle to p.
        axis = eye(n)[:, argmin(abs.(p))]
        r = axis - dot(p, axis) * p
    end
    q = normalize(r)
    q -= dot(p, q) * p  # A second step keeps q ⟂ p if z is almost a line.
    return polarization(z, p, normalize(q); is_linear = line)
end

# ------------------------------------------------------------------------------------------- the polarized harmonic spectrum

"""
    SpectrumComponent

One component `Re(w exp(2πi m t / T))` of a [`PolarizedHarmonicSpectrum`](@ref): the number `harmonic`, the sequence `piece` (−1 for the constant part
and the Nyquist frequency), the vector `phasor`, and the `circle`, which is `nothing` for an oscillation on a line.
"""
struct SpectrumComponent
    harmonic::Int
    piece::Int
    phasor::Vector{ComplexF64}
    circle::Union{Nothing,CircularComponent}
end

"""The radius of the circle of a component, or half the length of its line."""
component_size(c::SpectrumComponent) = c.circle === nothing ? norm(c.phasor) : circle_radius(c.circle)

"""The oriented orthonormal pair `√2 real(s_k), √2 imag(s_k)` of the plane of the sequences (k, n − k), for 0 < k < n/2."""
sequence_plane(n::Integer, k::Integer) = reim(sqrt(2) * balanced_set(SequenceTransform(n), k))

"""
    PolarizedHarmonicSpectrum(x; mode = :symmetry_fixed)

The components of a real periodic `T × n` signal in time, channels and geometry. Every step keeps the energy.

With the mode `:symmetry_fixed` every harmonic is split into its n sequences: the pair (k, n − k) is a pair of circles in one plane, and the zero and
alternating sequences are lines (Theorem 10). This is linear in x. With `:signal_adaptive` every harmonic is split in the plane of its own ellipse.
"""
struct PolarizedHarmonicSpectrum
    period::Int
    channels::Int
    mode::Symbol
    components::Vector{SpectrumComponent}
    function PolarizedHarmonicSpectrum(x::AbstractMatrix{<:Real}; mode::Symbol = :symmetry_fixed)
        mode in (:symmetry_fixed, :signal_adaptive) || throw(ArgumentError("The mode must be :symmetry_fixed or :signal_adaptive."))
        period, n = size(x)
        sequences = SequenceTransform(n)
        parts = [SpectrumComponent(0, -1, phasor(x, 0) / 2, nothing)]
        for m in 1:harmonic_count(period)
            z = phasor(x, m)
            if mode == :signal_adaptive
                r = polarization(z)
                append!(parts, [SpectrumComponent(m, 0, phasor(c), c) for c in (r.plus, r.minus)])
            else
                for (k, q) in zip(0:n-1, analyze(sequences, z))
                    circle = is_self_conjugate_sequence(n, k) ? nothing : CircularComponent(q, 2k < n, sequence_plane(n, min(k, n - k))...)
                    push!(parts, SpectrumComponent(m, k, q * balanced_set(sequences, k), circle))
                end
            end
        end
        iseven(period) && push!(parts, SpectrumComponent(period ÷ 2, -1, phasor(x, period ÷ 2) / 2, nothing))
        return new(period, n, mode, parts)
    end
end
Base.show(io::IO, s::PolarizedHarmonicSpectrum) =
    print(io, "PolarizedHarmonicSpectrum(T = ", s.period, ", N = ", s.channels, ", ", length(s.components), " components, ", s.mode, ")")

reconstruct(s::PolarizedHarmonicSpectrum) =
    sum(real([unit_root(s.period, c.harmonic * t) for t in 0:s.period-1] * transpose(c.phasor)) for c in s.components)
energy(s::PolarizedHarmonicSpectrum) =
    sum((c.harmonic == 0 || 2c.harmonic == s.period ? s.period : s.period / 2) * sum(abs2, c.phasor) for c in s.components)
