# Transforms of the cyclic symmetries: sequence components, Clarke components, joint and analytic transforms.

"""The unitary matrix of the discrete Fourier transform, with the entries `exp(−2πi m t / L)/√L`."""
dft_matrix(n::Integer) = [unit_root(n, j * k, -1) for j in 0:n-1, k in 0:n-1] / sqrt(n)

# Applies a function of vectors to every column, and to a vector itself
along_time(f, x::AbstractVector) = f(x)
along_time(f, x::AbstractMatrix) = reduce(hcat, [f(c) for c in eachcol(x)])

"""
    dft(x)

The unitary Fourier transform along time, for a vector or for every column of a matrix.
"""
dft(x::AbstractVecOrMat) = along_time(fft, x) / sqrt(size(x, 1))

"""The inverse of [`dft`](@ref)."""
idft(x::AbstractVecOrMat) = along_time(ifft, x) * sqrt(size(x, 1))

# ------------------------------------------------------------------------------------------- symmetrical components

"""
    SequenceTransform(n)

Symmetrical components of n phases. The columns of `matrix` are the balanced sets `s_k = (α^{ik})ᵢ/√n` with `α = exp(2πi/n)`, for
k = 0 … n − 1. They are the eigenvectors of every balanced (circulant) operator.
"""
struct SequenceTransform
    phases::Int
    matrix::Matrix{ComplexF64}
    function SequenceTransform(n::Integer)
        n >= 2 || throw(ArgumentError("At least two phases are needed."))
        return new(n, conj(dft_matrix(n)))
    end
end
Base.show(io::IO, s::SequenceTransform) = print(io, "SequenceTransform(", s.phases, ")")

"""The balanced set `s_k` of the sequence k (modulo n), a unit vector."""
balanced_set(s::SequenceTransform, k::Integer) = s.matrix[:, mod(k, s.phases)+1]

"""
    analyze(transform, u)

The components of a phasor vector: `Sᴴ u` for a [`SequenceTransform`](@ref) or a [`SparseSequenceRealization`](@ref), and `C u` for a
[`ClarkeTransform`](@ref). The columns of a matrix are transformed one by one.
"""
analyze(s::SequenceTransform, u::AbstractVecOrMat) = s.matrix' * u

"""The phasor vector `S q` of sequence components."""
synthesize(s::SequenceTransform, q::AbstractVecOrMat) = s.matrix * q

"""The part of u in the sequence k."""
sequence_component(s::SequenceTransform, u::AbstractVector, k::Integer) = (b = balanced_set(s, k); dot(b, u) * b)

"""The classical analysis matrix of Fortescue, `α^{ik}/n = S/√n`."""
fortescue_analysis_matrix(s::SequenceTransform) = s.matrix / sqrt(s.phases)

"""
    positive_sequence_bin(n, order = :abc)

The number k of the positive sequence: n − 1 if phase b lags phase a (`:abc`), and 1 for the order `:acb`.
"""
function positive_sequence_bin(n::Integer, order::Symbol = :abc)
    order in (:abc, :acb) || throw(ArgumentError("The order of the phases must be :abc or :acb."))
    return order == :abc ? n - 1 : 1
end

"""
    sequence_label(n, k, order = :abc)

The usual name of the sequence k: `:zero`, `:positive`, `:negative`, `:alternating` (k = n/2) or `:higher`.
"""
function sequence_label(n::Integer, k::Integer, order::Symbol = :abc)
    j = mod(k, n)
    j == 0 && return :zero
    2j == n && return :alternating
    j == positive_sequence_bin(n, order) && return :positive
    return j in (1, n - 1) ? :negative : :higher
end

"""
    ClarkeTransform(n)

The generalised Clarke matrix: a real orthogonal matrix with the rows zero sequence, cos₁, sin₁, cos₂, sin₂, …, and for even n the
alternating sequence.
"""
struct ClarkeTransform
    phases::Int
    pair_count::Int
    matrix::Matrix{Float64}
    function ClarkeTransform(n::Integer)
        n >= 3 || throw(ArgumentError("The Clarke transform needs n ≥ 3."))
        pairs = (n - 1) ÷ 2
        c = zeros(n, n)
        for i in 0:n-1
            c[1, i+1] = 1 / sqrt(n)
            for k in 1:pairs
                c[2k, i+1], c[2k+1, i+1] = sqrt(2 / n) .* reim(unit_root(n, k * i))
            end
            iseven(n) && (c[n, i+1] = (-1)^i / sqrt(n))
        end
        return new(n, pairs, c)
    end
end
Base.show(io::IO, c::ClarkeTransform) = print(io, "ClarkeTransform(", c.phases, ")")
analyze(c::ClarkeTransform, u::AbstractVecOrMat) = c.matrix * u
"""
    plane_outermorphism(c::ClarkeTransform, pairs = 1:c.pair_count)

The reduced transform from the n channels to the planes of some sequence pairs k.

It is an [`Outermorphism`](@ref) between Euclidean spaces with the two rows cosₖ, sinₖ for each pair, so it also maps bivectors, such as the
voltage-current bivector u ∧ i. The rows are orthonormal. The components it leaves out are lost.
"""
function plane_outermorphism(c::ClarkeTransform, pairs = 1:c.pair_count)
    !isempty(pairs) && allunique(pairs) && all(in(1:c.pair_count), pairs) ||
        throw(ArgumentError("Expected different pairs from 1 to $(c.pair_count)."))
    rows = reduce(vcat, [[2k, 2k + 1] for k in pairs])
    return Outermorphism(EuclideanQuadraticSpace(c.phases), EuclideanQuadraticSpace(length(rows)), c.matrix[rows, :])
end

"""
    PlaneTransfer

A 2 × 2 block of [`plane_transfers`](@ref): the map from the Clarke plane `pair` to the phasor plane of a sequence.
"""
struct PlaneTransfer
    sequence::Int
    pair::Int
    block::Matrix{Float64}
    orientation_preserving::Bool
    weight::Float64
end

"""
    SparseSequenceRealization(n)

The sequence components computed as a real Clarke transform and a sparse matrix with the entries 0, ±1 and ±1/√2 (Theorem 8):
`q₀ = Z₀`, `q_k = (Z_c − iZ_s)/√2` and `q_{n−k} = (Z_c + iZ_s)/√2`. `complex_transfer` is the sparse matrix and `transfer_matrix` its
real form.
"""
struct SparseSequenceRealization
    clarke::ClarkeTransform
    complex_transfer::Matrix{ComplexF64}
    transfer_matrix::Matrix{Float64}
    function SparseSequenceRealization(n::Integer)
        clarke = ClarkeTransform(n)
        m, r = zeros(ComplexF64, n, n), 1 / sqrt(2)
        m[1, 1] = 1
        for k in 1:clarke.pair_count
            m[k+1, 2k:2k+1] = [r, -im * r]
            m[n-k+1, 2k:2k+1] = [r, im * r]
        end
        iseven(n) && (m[n÷2+1, n] = 1)
        return new(clarke, m, realify(m))
    end
end
analyze(s::SparseSequenceRealization, u::AbstractVecOrMat) = s.complex_transfer * analyze(s.clarke, u)

"""
    plane_transfers(realization)

For every pair k, the [`PlaneTransfer`](@ref) into the sequence k, which reverses the orientation, and into n − k, which keeps it.
"""
function plane_transfers(s::SparseSequenceRealization)
    n = s.clarke.phases
    return [begin
                block = s.transfer_matrix[[target + 1, target + n + 1], [2k, 2k + 1]]
                PlaneTransfer(target, k, block, det(block) > 0, sqrt(abs(det(block))))
            end for k in 1:s.clarke.pair_count for target in (k, n - k)]
end

# ------------------------------------------------------------------------------------------- transforms of signals

"""
    joint_dft(x)

The unitary transform `X[k+1, m+1]` of a real `T × n` signal over sequences k and harmonics m (Theorem 3), an `n × T` matrix.
"""
joint_dft(x::AbstractMatrix) = permutedims(dft(permutedims(dft(permutedims(x)))))

"""
    inverse_joint_dft(X)

The real `T × n` signal of a spectrum with `X(−k, −m) = conj(X(k, m))`. An imaginary part is dropped.
"""
inverse_joint_dft(spectrum::AbstractMatrix) = real(idft(permutedims(idft(spectrum))))

"""The number of positive harmonics of a signal of period T without the constant part and the Nyquist frequency."""
harmonic_count(period::Integer) = (period + 1) ÷ 2 - 1

"""
    phasor(x, m)

The amplitude phasor `(2/T) Σ x(t) exp(−2πi m t / T)` of the harmonic m, so that `x(t) = Σ Re(phasor(x, m) exp(2πi m t / T))`.
"""
phasor(x::AbstractMatrix, m::Integer) = (t = size(x, 1); 2 / t * vec(transpose([unit_root(t, m * s, -1) for s in 0:t-1]) * x))

"""
    analytic_map(x)

The phasors of the harmonics 1, 2, … of a `T × n` signal, as rows. For signals without constant part and Nyquist frequency
`√(T/2) |analytic_map(x)| = |x|` (Corollary 4.1).
"""
analytic_map(x::AbstractMatrix) = (t = size(x, 1); 2 / t * along_time(fft, x)[2:harmonic_count(t)+1, :])

"""The real signal of period T of the phasors of [`analytic_map`](@ref)."""
inverse_analytic_map(phasors::AbstractMatrix, period::Integer) =
    real([unit_root(period, t * m) for t in 0:period-1, m in 1:size(phasors, 1)] * phasors)
