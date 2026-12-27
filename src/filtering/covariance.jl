# Covariances as square roots, and the conditioning that every filter of this module uses.
#
# An uncertain quantity is written as x = x̂ + S u + D c. The numbers u have the mean 0 and the variance 1 and are independent. The numbers c
# are completely unknown. S Sᵀ is the covariance. A measurement is a linear condition on u and c, and orthogonal transformations of u remove
# the part that it determines. No covariance is subtracted, so the result cannot lose its positive sign.

const RANK_TOLERANCE = 1e-14
const CONTRADICTION = 1e-8

"""A lower triangular matrix with at most n columns and the same product `S S'`."""
function compress(root::AbstractMatrix{T}) where {T}
    n, k = size(root)
    (n == 0 || k == 0) && return zeros(T, n, 0)
    r = qr(Matrix(root')).R
    return Matrix((ifelse.(real.(diag(r)) .< 0, -1.0, 1.0) .* r)')
end
row_norms(a) = [norm(view(a, i, :)) for i in axes(a, 1)]
block_diagonal(parts) = cat(parts...; dims = (1, 2))
"""The singular value decomposition with square factors, and an error-free result for empty matrices."""
function full_svd(a::AbstractMatrix{T}) where {T}
    isempty(a) && return (U = eye(T, size(a, 1)), S = Float64[], V = eye(T, size(a, 2)))
    f = svd(Matrix(a); full = true)
    return (U = f.U, S = f.S, V = Matrix(f.V))
end
# The unknown directions without the rows that are only rounding errors. `size` has the size of the numbers whose sum is a row. A later measurement would
# count such a row as a direction that it sees.
function without_rounding(unknown, size)
    unknown[row_norms(unknown).<=1e-13 .* size, :] .= 0
    return unknown
end
eye(::Type{T}, n) where {T} = Matrix{T}(I, n, n)
eye(n::Integer) = eye(Float64, n)
rank_of(s, limit) = count(>(limit), s)

# A noise covariance that a filter estimates, see noise_estimation.jl
abstract type EstimatedNoise end
const NoiseSource = Tuple{EstimatedNoise,Matrix{Float64}}

"""
    Covariance(root, unknown = nothing)

A covariance, stored as a square root S with `P = S S'`, and directions D about which nothing is known (the columns of `unknown`).

The filters for symmetric systems also use complex roots. The real and the imaginary part of the complex vector then have the joint covariance
`[Re P  -Im P; Im P  Re P]`.

See also [`covariance_from_matrix`](@ref), [`covariance_from_deviations`](@ref), [`zero_covariance`](@ref), [`unknown_covariance`](@ref),
[`covariance_matrix`](@ref), [`deviations`](@ref), [`propagate`](@ref).
"""
struct Covariance{T<:Union{Float64,ComplexF64}}
    root::Matrix{T}
    unknown::Matrix{T}
    # The parts M Σ Mᵀ that come from a NoiseEstimate, as pairs of the estimate and M. A filter uses them to improve the estimates.
    sources::Vector{NoiseSource}
    function Covariance(root::AbstractMatrix, unknown::Union{Nothing,AbstractMatrix} = nothing, sources = NoiseSource[])
        T = eltype(root) <: Complex || (unknown !== nothing && eltype(unknown) <: Complex) ? ComplexF64 : Float64
        d = unknown === nothing ? zeros(T, size(root, 1), 0) : unknown
        size(d, 1) == size(root, 1) || throw(ArgumentError("the unknown directions need one row for each coordinate"))
        all(isfinite, root) && all(isfinite, d) || throw(ArgumentError("the root must be finite"))
        return new{T}(Matrix{T}(root), Matrix{T}(d), sources)
    end
end
with_sources(p::Covariance, sources) = Covariance(p.root, p.unknown, sources)
without_sources(p::Covariance) = isempty(p.sources) ? p : with_sources(p, NoiseSource[])

"""The covariance with a symmetric positive semidefinite matrix."""
function covariance_from_matrix(p::AbstractMatrix{<:Real})
    n = size(p, 1)
    size(p, 2) == n || throw(ArgumentError("a covariance must be a square matrix"))
    unit = [d > 0 ? sqrt(d) : 1.0 for d in diag(p)]
    scaled = p ./ unit ./ unit'
    all(x -> abs(x) <= 1e-8, scaled - scaled') || throw(ArgumentError("a covariance must be symmetric"))
    f = eigen(Symmetric(0.5 * (scaled + scaled')))
    n > 0 && !(f.values[1] >= -1e-10 * max(1.0, f.values[end])) && throw(ArgumentError("a covariance must not have negative eigenvalues"))
    # An eigenvalue below the rounding error of the matrix is zero.
    values = [v > 1e-15 * n ? sqrt(v) : 0.0 for v in f.values]
    return Covariance(compress(unit .* f.vectors .* values'))
end
"""Independent coordinates with these standard deviations."""
function covariance_from_deviations(deviations::AbstractVector{<:Real})
    any(<(0), deviations) && throw(ArgumentError("a standard deviation must not be negative"))
    return Covariance(Matrix(Diagonal(Float64.(deviations))))
end
covariance_from_deviations(deviations::Real...) = covariance_from_deviations(collect(Float64, deviations))
"""The covariance of an exact quantity."""
zero_covariance(n::Integer) = Covariance(zeros(n, 0))
"""Nothing is known about the n coordinates, or about the given directions (the columns of a matrix)."""
unknown_covariance(directions::AbstractMatrix) = Covariance(zeros(size(directions, 1), 0), directions)
unknown_covariance(n::Integer) = unknown_covariance(eye(n))

sized(p::Covariance, n) = dimension(p) == n ? p : throw(ArgumentError("expected a covariance of $n coordinates, not of $(dimension(p))"))
"""
    covariance(value, n)

A covariance of n coordinates from a [`Covariance`](@ref), a matrix, a vector of variances, one variance, or `nothing` for zero.

A [`NoiseEstimate`](@ref) gives its present value. If it has fewer coordinates, it is repeated for each object.
"""
covariance(::Nothing, n::Integer) = zero_covariance(n)
covariance(p::Covariance, n::Integer) = sized(p, n)
covariance(p::AbstractMatrix, n::Integer) = sized(covariance_from_matrix(p), n)
covariance(v::Real, n::Integer) = covariance(fill(Float64(v), n), n)
function covariance(v::AbstractVector{<:Real}, n::Integer)
    any(<(0), v) && throw(ArgumentError("a variance must not be negative"))
    return sized(covariance_from_deviations(sqrt.(v)), n)
end

dimension(p::Covariance) = size(p.root, 1)
"""False if nothing is known about some direction."""
is_finite(p::Covariance) = size(p.unknown, 2) == 0
"""The matrix `S S'`. An error if a direction is unknown."""
function covariance_matrix(p::Covariance)
    is_finite(p) || throw(ArgumentError("the covariance has directions about which nothing is known"))
    return p.root * p.root'
end
"""The standard deviation of each coordinate, infinite if an unknown direction moves it."""
function deviations(p::Covariance)
    sizes = row_norms(p.unknown)
    limit = 1e-12 * maximum(sizes; init = 0.0)
    return ifelse.(sizes .> limit, Inf, row_norms(p.root))
end
"""
A matrix W with `|W e|² = e' P⁻¹ e`. It has no rows for unknown directions, which count as zero. An error if some direction is exact.
"""
function whitening(p::Covariance)
    n = dimension(p)
    exact() = throw(ArgumentError("an exact direction has no weight"))
    sizes = row_norms([p.root p.unknown])
    (n == 0 || any(iszero, sizes)) && exact()
    s, d = p.root ./ sizes, p.unknown ./ sizes
    rest = eye(eltype(p.root), n)
    if size(d, 2) > 0
        f = full_svd(d)
        rest = f.U[:, rank_of(f.S, 1e-13)+1:end]'
    end
    root = compress(rest * s)
    k = size(rest, 1)
    (size(root, 2) < k || k > 0 && svdvals(root)[end] <= 1e-13) && exact()
    return (LowerTriangular(root) \ Matrix(rest)) ./ sizes'
end

"""
    propagate(P::Covariance, F)

The covariance of `F x`, for a matrix F or an [`Outermorphism`](@ref).
"""
propagate(p::Covariance, f::Outermorphism) = propagate(p, map_matrix(f))
function propagate(p::Covariance, f::AbstractMatrix)
    unknown = f * p.unknown
    if !isempty(unknown)
        # The directions that F removes, or that become dependent, leave the list.
        limit = 1e-13 * norm(abs.(f) * abs.(p.unknown))
        d = svd(unknown)
        rank = rank_of(d.S, limit)
        rank < size(unknown, 2) && (unknown = d.U[:, 1:rank] .* d.S[1:rank]')
        unknown = without_rounding(unknown, abs.(f) * row_norms(p.unknown))
    end
    return Covariance(compress(f * p.root), unknown, NoiseSource[(e, f * m) for (e, m) in p.sources])
end
"""The covariance of the sum of two independent quantities."""
function Base.:+(p::Covariance, q::Covariance)
    unknown = [p.unknown q.unknown]
    is_finite(p) || is_finite(q) || (unknown = propagate(unknown_covariance(unknown), eye(dimension(p))).unknown)
    return Covariance(compress([p.root q.root]), unknown, [p.sources; q.sources])
end
"""The covariance of some of the coordinates."""
Base.getindex(p::Covariance, rows) = propagate(p, eye(dimension(p))[rows, :])
"""The covariance of independent quantities, one after the other."""
function join_covariances(parts::Covariance...)
    n, start, sources = sum(dimension, parts), 0, NoiseSource[]
    for p in parts
        for (e, m) in p.sources
            whole = zeros(n, size(m, 2))
            whole[start+1:start+dimension(p), :] = m
            push!(sources, (e, whole))
        end
        start += dimension(p)
    end
    return Covariance(block_diagonal([p.root for p in parts]), block_diagonal([p.unknown for p in parts]), sources)
end
# Some of the coordinates, or a multiplication of each coordinate by a factor, with the rows of the present root
select_rows(p::Covariance, rows) = Covariance(p.root[rows, :], p.unknown[rows, :], NoiseSource[(e, m[rows, :]) for (e, m) in p.sources])
scale_rows(p::Covariance, factors) = Covariance(factors .* p.root, factors .* p.unknown, NoiseSource[(e, factors .* m) for (e, m) in p.sources])
"""`e' P⁻¹ e`. Unknown directions count as zero. The result is infinite if the error leaves the range of P."""
function normalized_square(p::Covariance, e::AbstractVector)
    n = dimension(p)
    c = Conditioning(p, eye(n), zero_covariance(n))
    try
        return sum(abs2, whiten(c, e, abs.(e)))
    catch error
        error isa ArgumentError || rethrow()
        return Inf
    end
end
Base.show(io::IO, p::Covariance) = print(io, "Covariance(deviations = ", deviations(p), ")")

"""
    Conditioning(prior, h, noise, shared = nothing)

The measurement `z = H x + v` of `x = x̂ + S u + D c`. `shared` is the derivative of the measurement by the numbers u, if the noise shares them
with the state. Then H is used only for the unknown directions and for the size of the numbers.
"""
struct Conditioning{T}
    scale::Vector{Float64}
    first::Union{Nothing,Matrix{T}}
    rest::Matrix{T}
    order::Vector{Int}
    rank::Int
    unknown_rank::Int
    triangle::Matrix{T}
    others::Matrix{T}
    along::Matrix{T}
    posterior::Covariance{T}
    log_volume::Float64
end
function Conditioning(prior::Covariance, h::AbstractMatrix, noise::Covariance, shared::Union{Nothing,AbstractMatrix} = nothing)
    is_finite(noise) || throw(ArgumentError("the noise must have a finite covariance"))
    r = noise.root
    n, m = dimension(prior), size(h, 1)
    seen_part = shared === nothing ? h * prior.root : shared
    T = promote_type(eltype(prior.root), eltype(seen_part), eltype(r))
    a = Matrix{T}([seen_part r])
    s = Matrix{T}([prior.root zeros(n, size(r, 2))])
    # Rows of size 1. The size is the one before any cancellation, so a small remainder counts as zero.
    sizes = (shared === nothing ? abs.(h) * row_norms(prior.root) : row_norms(shared)) + row_norms(r)
    sizes_unknown = abs.(h) * row_norms(prior.unknown)
    b = Matrix{T}(h * prior.unknown)
    seen = row_norms(b) .> 1e-12 .* sizes_unknown
    b[.!seen, :] .= 0
    scale = ifelse.(seen, sizes_unknown, sizes)
    scale = ifelse.(scale .> 0, scale, 1.0)
    a, b = a ./ scale, b ./ scale
    first, rest, unknown, unknown_rank, log_volume = nothing, eye(T, m), Matrix{T}(prior.unknown), 0, 0.0
    if any(seen)
        f = full_svd(b)
        unknown_rank = rank_of(f.S, 1e-12)
        known = 1:unknown_rank
        first = unknown * (f.V[:, known] ./ f.S[known]') * f.U[:, known]'
        rest = Matrix(f.U[:, unknown_rank+1:end]')
        s = s - first * a
        a = rest * a
        unknown = without_rounding(unknown * f.V[:, unknown_rank+1:end], row_norms(unknown))
        log_volume += sum(log, f.S[known]; init = 0.0)
    end
    k = size(a, 2)
    q, rr, order, rank = eye(T, k), zeros(T, k, size(a, 1)), collect(axes(a, 1)), 0
    if !isempty(a)
        f = qr(Matrix(a'), ColumnNorm())
        q, order = f.Q * eye(T, k), f.p
        rr = f.R
        rank = rank_of(abs.(diag(rr)), RANK_TOLERANCE * max(k, m))
    end
    triangle = Matrix(rr[1:rank, 1:rank]')
    posterior = Covariance(compress(s * q[:, rank+1:end]), unknown)
    used = first !== nothing || rank == m ? scale : scale[order[1:rank]]
    log_volume += sum(x -> log(abs(x)), diag(triangle); init = 0.0) + sum(log, used; init = 0.0)
    return Conditioning{T}(scale, first, rest, order, rank, unknown_rank, triangle, Matrix(rr[1:rank, rank+1:end]'), s * q[:, 1:rank], posterior, log_volume)
end
"""
The innovation in units of its standard deviations. The columns of a matrix are separate innovations. An error if exact parts of the measurement
contradict each other or the state. `sizes` has the size of the numbers whose difference is the innovation.
"""
function whiten(c::Conditioning, innovation::AbstractVecOrMat, sizes = zero(real.(innovation)))
    e = selectdim(c.rest * (innovation ./ c.scale), 1, c.order)
    known, left = 1:c.rank, c.rank+1:length(c.order)
    y = c.rank > 0 ? LowerTriangular(c.triangle) \ Array(selectdim(e, 1, known)) : Array(selectdim(e, 1, known))
    if !isempty(left)
        rest = selectdim(e, 1, left) - c.others * y
        full = (sizes + abs.(innovation)) ./ c.scale
        for j in axes(rest, 2)
            maximum(abs, view(rest, :, j)) > CONTRADICTION * norm(view(full, :, j)) &&
                throw(ArgumentError("an exact measurement contradicts the state or another exact measurement"))
        end
    end
    return y
end
"""The change of the estimate."""
shift(c::Conditioning, innovation, whitened) =
    c.first === nothing ? c.along * whitened : c.along * whitened + c.first * (innovation ./ c.scale)
"""The matrix K with `shift = K * innovation`."""
function gain(c::Conditioning{T}) where {T}
    k = c.first === nothing ? zeros(T, size(c.along, 1), length(c.scale)) : c.first
    c.rank > 0 && (k = k + c.along * (LowerTriangular(c.triangle) \ c.rest[c.order[1:c.rank], :]))
    return k ./ c.scale'
end
# The matrix W with whiten(e) = W e. WᵀW is the inverse of the covariance S of the innovation, without the directions about which nothing was known before.
whitening_matrix(c::Conditioning{T}) where {T} = c.rank == 0 ? zeros(T, 0, length(c.scale)) :
                                                 (LowerTriangular(c.triangle) \ c.rest[c.order[1:c.rank], :]) ./ c.scale'
"""
The logarithm of the density of the measurement. A direction about which nothing was known before has no finite density. Its infinite constant is
left out.
"""
log_likelihood(c::Conditioning, whitened) = -0.5 * (sum(abs2, whitened) + (c.rank + c.unknown_rank) * log(2pi)) - c.log_volume
