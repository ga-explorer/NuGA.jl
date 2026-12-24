# Operators of the symmetry classes, and the distance of an operator from a class.

"""
    project(A, group)

The operator nearest to A that commutes with a symmetry group: its [`average`](@ref).
"""
project(a::AbstractMatrix{<:Real}, g::SymmetryGroup) = average(g, a)

"""
    rho(A, group)

The relative distance `|A − average(A)|/|A|` of an operator from those that commute with the group, a number in [0, 1].
"""
rho(a::AbstractMatrix{<:Real}, g::SymmetryGroup) = iszero(a) ? 0.0 : norm(a - average(g, a)) / norm(a)

"""
    nested_residual(A, smaller, larger)

For a group and a subgroup of it: the squared distances of A from the class of the smaller group and of the larger group, and the squared
distance between the two projections. By Theorem 2 `to_large = to_small + between`; `pythagoras_defect` is the error of this.
"""
function nested_residual(a::AbstractMatrix{<:Real}, smaller::SymmetryGroup, larger::SymmetryGroup)
    p, q = average(smaller, a), average(larger, a)
    to_small, to_large, between = sum(abs2, a - p), sum(abs2, a - q), sum(abs2, p - q)
    return (; to_small, to_large, between, pythagoras_defect = abs(to_large - (to_small + between)))
end

"""The part `½(A − JAJ)` of A that commutes with a complex structure J."""
complex_linear_part(a::AbstractMatrix, j::AbstractMatrix) = 0.5 * (a - j * a * j)

"""The part `½(A + JAJ)` of A that anticommutes with a complex structure J."""
conjugate_linear_part(a::AbstractMatrix, j::AbstractMatrix) = 0.5 * (a + j * a * j)

"""The relative size `|AJ − JA|/(2|A|)` of the part of A that anticommutes with J."""
rho_j(a::AbstractMatrix, j::AbstractMatrix) = iszero(a) ? 0.0 : norm(commutator_of(a, j)) / (2norm(a))

# ------------------------------------------------------------------------------------------- balanced operators at one frequency

"""
    CirculantOperator(first_column)

A balanced operator on n phasors: the matrix `Z_ij = c_{(i−j) mod n}`. The balanced sets are its eigenvectors, and `eigenvalues[k+1]` is the
gain of the sequence k. An operator is applied as a function: `Z(u)`.
"""
struct CirculantOperator
    first_column::Vector{ComplexF64}
    matrix::Matrix{ComplexF64}
    eigenvalues::Vector{ComplexF64}
    function CirculantOperator(c::AbstractVector{<:Number})
        n = length(c)
        return new(c, [c[mod(i - j, n)+1] for i in 0:n-1, j in 0:n-1], fft(ComplexF64.(c)))
    end
end
Base.Matrix(z::CirculantOperator) = copy(z.matrix)
Base.show(io::IO, z::CirculantOperator) = print(io, "CirculantOperator(", z.first_column, ")")
(z::CirculantOperator)(u::AbstractVecOrMat) = z.matrix * u

"""
    random_circulant([rng], n; reciprocal = false)

A [`CirculantOperator`](@ref) with random complex entries. It is symmetric if `reciprocal` is true.
"""
function random_circulant(rng::AbstractRNG, n::Integer; reciprocal::Bool = false)
    c = complex.(randn(rng, n), randn(rng, n))
    reciprocal && foreach(k -> c[n-k+1] = c[k+1], 1:n÷2)
    return CirculantOperator(c)
end
random_circulant(n::Integer; options...) = random_circulant(default_rng(), n; options...)

"""The product `Z u` computed in sequence components, `S diag(λ) Sᴴ u` (Proposition 3.1)."""
apply_via_sequences(z::CirculantOperator, u::AbstractVector) =
    (s = SequenceTransform(length(u)); synthesize(s, z.eigenvalues .* analyze(s, u)))

"""The product `Z u` computed as the sum of the responses to the balanced sets of u."""
apply_via_balanced_sets(z::CirculantOperator, u::AbstractVector) =
    (s = SequenceTransform(length(u)); vec(sum(z.matrix * (s.matrix .* transpose(analyze(s, u))); dims = 2)))

"""
    draft_route(Z, u)

A counterexample from the C# library: balanced sets weighted by the phasors of the *phases* give `diag(λ) u` and not `Z u`.
"""
draft_route(z::CirculantOperator, u::AbstractVector) =
    (s = SequenceTransform(length(u)); analyze(s, vec(sum(z.matrix * (s.matrix .* transpose(u)); dims = 2))))

"""True if the matrix is symmetric, relative to its norm."""
is_reciprocal(z::CirculantOperator, tolerance::Real = 1e-12) =
    norm(z.matrix - transpose(z.matrix)) <= tolerance * max(1.0, norm(z.matrix))

"""The largest `|λ_k − λ_{n−k}|`, which is zero for a reciprocal operator (Theorem 9d)."""
reciprocity_gap(z::CirculantOperator) = maximum(abs, z.eigenvalues[2:end] - reverse(z.eigenvalues[2:end]); init = 0.0)

# ------------------------------------------------------------------------------------------- convolutions

"""
    ConvolutionOperator(taps)

The periodic convolution `y(t) = Σ_s h(s) x(t − s)` of a `T × N` signal with real matrices, given as a `T × N × N` array. Use it as a function:
`h(x)`.

If the matrices commute with a group Γ of the channels, these are all operators that commute with Γ and with the time shifts (Theorem 3).
"""
struct ConvolutionOperator
    taps::Array{Float64,3}
    function ConvolutionOperator(taps::AbstractArray{<:Real,3})
        size(taps, 1) >= 1 && size(taps, 2) == size(taps, 3) || throw(DimensionMismatch("The taps must be a T × N × N array with T ≥ 1."))
        return new(taps)
    end
end
Base.show(io::IO, h::ConvolutionOperator) = print(io, "ConvolutionOperator(T = ", size(h.taps, 1), ", N = ", size(h.taps, 2), ")")

"""
    convolution_from_circulant_kernel(kernel)

The balanced convolution whose tap s is the circulant matrix with the first column `kernel[:, s+1]`, for an `n × T` matrix.
"""
function convolution_from_circulant_kernel(kernel::AbstractMatrix{<:Real})
    n, period = size(kernel)
    return ConvolutionOperator([kernel[mod(i - j, n)+1, s] for s in 1:period, i in 1:n, j in 1:n])
end

"""
    random_equivariant_convolution([rng], channel_group, T)

A [`ConvolutionOperator`](@ref) with random taps that commute with a channel group.
"""
random_equivariant_convolution(rng::AbstractRNG, g::SymmetryGroup, period::Integer) =
    ConvolutionOperator(stack([average(g, randn(rng, dimension(g), dimension(g))) for _ in 1:period]; dims = 1))
random_equivariant_convolution(g::SymmetryGroup, period::Integer) = random_equivariant_convolution(default_rng(), g, period)

function (h::ConvolutionOperator)(x::AbstractMatrix{<:Real})
    period, n, _ = size(h.taps)
    size(x) == (period, n) || throw(DimensionMismatch("Expected a $period × $n signal."))
    y = zeros(period, n)
    for t in 1:period, s in 1:period
        y[t, :] += h.taps[s, :, :] * x[mod1(t - s + 1, period), :]
    end
    return y
end

"""The matrices `Ĥ(m) = Σ h(s) exp(−2πi m s / T)` of all harmonics, a `T × N × N` array."""
transfer_matrices(h::ConvolutionOperator) = mapslices(fft, h.taps; dims = 1)

"""
    transfer_surface(h)

The gains `H[k+1, m+1] = s_kᴴ Ĥ(m) s_k` of a convolution with circulant taps, an `N × T` matrix. The transforms of input and output are
related by `Y = H .* X` with [`joint_dft`](@ref).
"""
function transfer_surface(h::ConvolutionOperator)
    s, ĥ = SequenceTransform(size(h.taps, 2)).matrix, transfer_matrices(h)
    return reduce(hcat, [diag(s' * ĥ[m, :, :] * s) for m in 1:size(ĥ, 1)])
end

"""
    signal_matrix(h)

The matrix of the convolution on signals written as the vector `vec(x')`. The block (t, t′) is `h(t − t′)`.
"""
signal_matrix(h::ConvolutionOperator) = (t = size(h.taps, 1); reduce(vcat, [reduce(hcat, [h.taps[mod(i - j, t)+1, :, :] for j in 1:t]) for i in 1:t]))

# ------------------------------------------------------------------------------------------- the Hilbert transform

# The harmonics with a sign: not the constant part and, for even T, not the Nyquist frequency
is_signed_harmonic(period, m) = m != 0 && 2m != period
hilbert_multipliers(period::Integer) = [is_signed_harmonic(period, m) ? (2m < period ? -1.0im : 1.0im) : 0.0im for m in 0:period-1]

# The real T × T matrix of a multiplier of the harmonics, on every channel
harmonic_multiplier_matrix(multipliers, channels) =
    (f = dft_matrix(length(multipliers)); kron(real(f' * (multipliers .* f)), eye(channels)))

"""
    hilbert(x)

The periodic Hilbert transform of a real signal, channel by channel: the harmonic m is multiplied by `−i sign(m)`, and the constant part and the
Nyquist frequency become zero.
"""
hilbert(x::AbstractVecOrMat{<:Real}) = along_time(c -> real(ifft(hilbert_multipliers(length(c)) .* fft(c))), x)

"""
    hilbert_matrix(T, N = 1)

The matrix of [`hilbert`](@ref) on signals written as `vec(x')`. Its square is `−zero_mean_projector`, and it commutes with every time-invariant
operator (Theorem 4).
"""
hilbert_matrix(period::Integer, channels::Integer = 1) = harmonic_multiplier_matrix(hilbert_multipliers(period), channels)

"""The projector on the signals without constant part and Nyquist frequency."""
zero_mean_projector(period::Integer, channels::Integer = 1) =
    harmonic_multiplier_matrix(Float64[is_signed_harmonic(period, m) for m in 0:period-1], channels)

"""
    conjugate_part_on_zero_mean(A, T, N = 1)

The part `½(P A P + H A H)` of an operator on signals that anticommutes with the Hilbert transform. It is zero for time-invariant operators.
"""
function conjugate_part_on_zero_mean(a::AbstractMatrix{<:Real}, period::Integer, channels::Integer = 1)
    h, p = hilbert_matrix(period, channels), zero_mean_projector(period, channels)
    return 0.5 * (p * a * p + h * a * h)
end

# ------------------------------------------------------------------------------------------- operators in a rotating frame

"""
    RotatingFrameOperator(base_bin, a, b)

An operator on complex periodic signals `z(t) = x_α + i x_β` that is time-invariant in a rotating ("dq") frame. With `z_dq = exp(−iω₀t) z` it is
`z_dq -> a ∗ z_dq + b ∗ conj(z_dq)`, where ω₀ is the harmonic `base_bin`. These are the operators that commute with the twisted shifts (Theorem 5).
The harmonic m is coupled with its mirror image `2 base_bin − m` only. Use it as a function: `op(z)`.
"""
struct RotatingFrameOperator
    base_bin::Int
    a::Vector{ComplexF64}
    b::Vector{ComplexF64}
    a_hat::Vector{ComplexF64}
    b_hat::Vector{ComplexF64}
    function RotatingFrameOperator(base_bin::Integer, a::AbstractVector{<:Number}, b::AbstractVector{<:Number})
        length(a) == length(b) >= 1 || throw(DimensionMismatch("The kernels a and b must have the same length."))
        return new(mod(base_bin, length(a)), a, b, fft(ComplexF64.(a)), fft(ComplexF64.(b)))
    end
end
Base.show(io::IO, op::RotatingFrameOperator) = print(io, "RotatingFrameOperator(T = ", length(op.a), ", base_bin = ", op.base_bin, ")")

"""The operator with constant gains on the d axis and the q axis of the rotating frame."""
function rotating_frame_from_dq_gains(period::Integer, base_bin::Integer, d_gain::Real, q_gain::Real)
    unit = [t == 1 ? 1.0 : 0.0 for t in 1:period]
    return RotatingFrameOperator(base_bin, (d_gain + q_gain) / 2 * unit, (d_gain - q_gain) / 2 * unit)
end

"""The operator whose kernels have the given Fourier transforms (without a scale factor)."""
rotating_frame_from_multipliers(base_bin::Integer, a::AbstractVector{<:Number}, b::AbstractVector{<:Number}) =
    RotatingFrameOperator(base_bin, ifft(ComplexF64.(a)), ifft(ComplexF64.(b)))

function (op::RotatingFrameOperator)(z::AbstractVecOrMat{<:Number})
    period = length(op.a)
    size(z, 1) == period || throw(DimensionMismatch("Expected $period samples."))
    frame = [unit_root(period, op.base_bin * t) for t in 0:period-1]
    return along_time(z) do x
        dq = conj(frame) .* x
        frame .* ifft(op.a_hat .* fft(dq) + op.b_hat .* fft(conj(dq)))
    end
end

"""The matrix of the operator on `[real(z); imag(z)]`."""
function signal_matrix(op::RotatingFrameOperator)
    unit = Matrix{ComplexF64}(I, length(op.a), length(op.a))
    y = op([unit im * unit])
    return [real(y); imag(y)]
end

"""The harmonic `2 base_bin − m` that is coupled with the harmonic m."""
mirror_bin(op::RotatingFrameOperator, m::Integer) = mod(2op.base_bin - m, length(op.a))

"""
    frequency_response(op, m)

The gain from the harmonic m to itself, and the gain from the conjugate of the harmonic m to its mirror image.
"""
frequency_response(op::RotatingFrameOperator, m::Integer) =
    (op.a_hat[mod(m - op.base_bin, length(op.a))+1], op.b_hat[mod(op.base_bin - m, length(op.a))+1])

"""The relative size `|B|/√(|A|² + |B|²)` of the conjugate part for the harmonic m."""
function pair_rho(op::RotatingFrameOperator, m::Integer)
    direct, mirror = abs.(frequency_response(op, m))
    size = hypot(direct, mirror)
    return size == 0 ? 0.0 : mirror / size
end

"""The matrix `[A(ν) B(ν); conj(B(−ν)) conj(A(−ν))]` of the harmonic ν in the rotating frame (Theorem 20)."""
function augmented_block(op::RotatingFrameOperator, ν::Integer)
    i, j = mod(ν, length(op.a)) + 1, mod(-ν, length(op.a)) + 1
    return [op.a_hat[i] op.b_hat[i]; conj(op.b_hat[j]) conj(op.a_hat[j])]
end

"""The smallest eigenvalue of the Hermitian parts of all [`augmented_block`](@ref) matrices, which is that of the symmetric part of the operator."""
min_augmented_hermitian_eigenvalue(op::RotatingFrameOperator) =
    minimum(eigmin(Hermitian(m + m') / 2) for m in (augmented_block(op, ν) for ν in 0:length(op.a)-1))

"""The twisted shift by s samples in real form, which commutes with the operator."""
twisted_shift(op::RotatingFrameOperator, s::Integer) = realify(twisted_shift_matrix(length(op.a), op.base_bin, s))

# ------------------------------------------------------------------------------------------- several coupled circuits

"""
    transposed_line(n, self_terms, mutual_terms)

The impedance matrix of c transposed circuits with n phases each, circuit after circuit. The block (a, b) has `self_terms[a, b]` on its diagonal
and `mutual_terms[a, b]` elsewhere.
"""
function transposed_line(n::Integer, self_terms::AbstractMatrix{<:Number}, mutual_terms::AbstractMatrix{<:Number})
    size(self_terms, 1) == size(self_terms, 2) && size(self_terms) == size(mutual_terms) ||
        throw(DimensionMismatch("The tables of self and mutual terms must be c × c matrices."))
    return kron(self_terms - mutual_terms, eye(n)) + kron(mutual_terms, ones(n, n))
end

"""The matrix in sequence components, `(I ⊗ S)ᴴ Z (I ⊗ S)`."""
function sequence_domain(z::AbstractMatrix{<:Number}, n::Integer)
    size(z, 1) == size(z, 2) && size(z, 1) % n == 0 || throw(DimensionMismatch("Z must be a square matrix of size c·n."))
    s = kron(eye(size(z, 1) ÷ n), SequenceTransform(n).matrix)
    return s' * z * s
end

"""The c × c network matrix of every sequence, a vector of n matrices (Proposition 12.1)."""
sequence_networks(z::AbstractMatrix{<:Number}, n::Integer) = (q = sequence_domain(z, n); [q[k:n:end, k:n:end] for k in 1:n])

"""The impedance matrix of the network matrices of [`sequence_networks`](@ref), without coupling between sequences."""
function from_sequence_networks(networks::AbstractVector{<:AbstractMatrix})
    n, c = length(networks), size(networks[1], 1)
    q = zeros(ComplexF64, c * n, c * n)
    foreach(k -> q[k:n:end, k:n:end] = networks[k], 1:n)
    s = kron(eye(c), SequenceTransform(n).matrix)
    return s * q * s'
end

"""The norm of the coupling between different sequences. It is zero if every n × n block is circulant."""
function off_sequence_coupling(z::AbstractMatrix{<:Number}, n::Integer)
    q = sequence_domain(z, n)
    return norm([(i - j) % n == 0 ? zero(eltype(q)) : q[i, j] for i in axes(q, 1), j in axes(q, 2)])
end

"""The network of the zero sequence, `self + (n − 1) mutual`, and that of all other sequences, `self − mutual`."""
predicted_networks(n::Integer, self_terms, mutual_terms) = (self_terms + (n - 1) * mutual_terms, self_terms - mutual_terms)

# ------------------------------------------------------------------------------------------- invariants

"""The error of `|x|² = Σ |X(k, m)|²` for the [`joint_dft`](@ref) (Theorem 9a)."""
parseval_defect(x::AbstractMatrix{<:Real}) = abs(sum(abs2, x) - sum(abs2, joint_dft(x)))

# X(−k, −m)
mirrored(s::AbstractMatrix) = [s[mod(-k, size(s, 1))+1, mod(-m, size(s, 2))+1] for k in 0:size(s, 1)-1, m in 0:size(s, 2)-1]

"""The largest `|X(−k, −m) − conj(X(k, m))|`, which is zero for the spectrum of a real signal (Theorem 9b)."""
real_pairing_defect(spectrum::AbstractMatrix{<:Number}) = maximum(abs, mirrored(spectrum) - conj(spectrum))

"""True for the sequences that are real: k = 0 and, for even n, k = n/2."""
is_self_conjugate_sequence(n::Integer, k::Integer) = mod(2k, n) == 0
