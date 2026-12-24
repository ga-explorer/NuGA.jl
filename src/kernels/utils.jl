# Small kernels: conversions, dot products in a fixed lane order, compensated sums and scalar helpers.
#
# The dot products add the terms in four lanes and combine the lanes as (l1 + l2) + (l3 + l4). NuGA.NET and NuGApy use
# the same order, so results are bit-identical on every CPU and across the libraries.

const INV_SQRT2 = 0.70710678118654752440
const TINY = nextfloat(0.0)          # smallest positive number, to avoid a division by zero
const Vec = AbstractVector{<:Real}
const Mat = AbstractMatrix{<:Real}

# ---------------------------------------------------------------------------------------------- conversions

"""
    as_vector(v, n = nothing) -> Vector{Float64}

Convert a vector, tuple, or matrix with one row or column. Checks the length if `n` is given.
The result can share memory with `v`.
"""
as_vector(v::Vector{Float64}) = v
as_vector(v::AbstractVector{<:Real}) = Vector{Float64}(v)
as_vector(v::Tuple) = Float64[v...]
function as_vector(v::AbstractMatrix{<:Real})
    1 in size(v) || throw(DimensionMismatch("expected a vector, got a matrix of size $(size(v))"))
    return Vector{Float64}(vec(v))
end
function as_vector(v, n::Integer)
    x = as_vector(v)
    length(x) == n || throw(DimensionMismatch("expected a vector of length $n, got length $(length(x))"))
    return x
end

"""
    as_matrix(m, rows = nothing, cols = nothing) -> Matrix{Float64}

Convert a matrix, a vector (one column) or a list of vectors (one column each). Checks the size if it is given.
The result can share memory with `m`.
"""
as_matrix(m::Matrix{Float64}) = m
as_matrix(m::AbstractMatrix{<:Real}) = Matrix{Float64}(m)
as_matrix(v::AbstractVector{<:Real}) = reshape(Vector{Float64}(v), :, 1)
as_matrix(vs::AbstractVector{<:AbstractVector}) = reduce(hcat, (as_vector(v) for v in vs))
function as_matrix(m, rows::Integer, cols::Union{Nothing,Integer} = nothing)
    x = as_matrix(m)
    size(x, 1) == rows || throw(DimensionMismatch("expected $rows rows, got $(size(x, 1))"))
    cols === nothing || size(x, 2) == cols || throw(DimensionMismatch("expected $cols columns, got $(size(x, 2))"))
    return x
end

"""Columns of a list of vectors as a matrix with `n` rows, also for an empty list."""
columns(vs, n::Integer) = isempty(vs) ? zeros(n, 0) : reduce(hcat, vs)::Matrix{Float64}

eye(n::Integer) = Matrix{Float64}(I, n, n)

# ------------------------------------------------------------------------- dot products in a fixed lane order

"""
    lane_sum(f, n)

`f(1) + f(2) + … + f(n)`: term `i` goes to lane `i mod 4`, the lanes are combined as `(l1 + l2) + (l3 + l4)`, and the
last `n mod 4` terms are added one at a time.
"""
@inline function lane_sum(f::F, n::Int) where {F}
    m = 4 * (n ÷ 4)
    total = 0.0
    if m > 0
        l1, l2, l3, l4 = f(1), f(2), f(3), f(4)
        @inbounds for i in 5:4:m
            l1 += f(i)
            l2 += f(i + 1)
            l3 += f(i + 2)
            l4 += f(i + 3)
        end
        total = ((l1 + 0.0) + (l2 + 0.0)) + ((l3 + 0.0) + (l4 + 0.0))
    end
    @inbounds for i in m+1:n
        total += f(i)
    end
    return total
end

"""
    lane_dot(a, b)

`Σ aᵢ bᵢ` in the fixed lane order.
"""
function lane_dot(a::Vec, b::Vec)
    length(a) == length(b) || throw(DimensionMismatch("vector lengths differ"))
    return lane_sum(i -> @inbounds(a[i] * b[i]), length(a))
end

"""
    diagonal_dot(a, b, d)

`Σ aᵢ (dᵢ bᵢ)` in the fixed lane order.
"""
function diagonal_dot(a::Vec, b::Vec, d::Vec)
    length(a) == length(b) == length(d) || throw(DimensionMismatch("vector lengths differ"))
    return lane_sum(i -> @inbounds(a[i] * (d[i] * b[i])), length(a))
end

"""
    cross_product(a, x)

`AᵀX`, each entry in the fixed lane order.
"""
function cross_product(a::Mat, x::Mat)
    size(a, 1) == size(x, 1) || throw(DimensionMismatch("row counts differ"))
    r = zeros(size(a, 2), size(x, 2))
    n = size(a, 1)
    @inbounds for j in axes(x, 2), i in axes(a, 2)
        r[i, j] = lane_sum(l -> @inbounds(a[l, i] * x[l, j]), n)
    end
    return r
end

"""
    symmetric_multiply(m, x)

`M x` for a symmetric matrix and a vector or matrix `x`, each entry in the fixed lane order.
"""
symmetric_multiply(m::Mat, x::Vec) = vec(cross_product(m, reshape(x, :, 1)))
symmetric_multiply(m::Mat, x::Mat) = cross_product(m, x)

"""Copy the strict lower triangle to the upper one."""
function mirror_lower!(g::Matrix{Float64})
    @inbounds for j in axes(g, 2), i in 1:j-1
        g[i, j] = g[j, i]
    end
    return g
end

"""
    symmetric_gram(b, mb)

Gram matrix `(MB)ᵀ B`, exactly symmetric.
"""
symmetric_gram(b::Mat, mb::Mat) = mirror_lower!(cross_product(mb, b))

"""
    symmetrize(a)

Copy of `a` whose upper triangle mirrors the lower one.
"""
symmetrize(a::Mat) = mirror_lower!(Matrix{Float64}(a))

"""
    symmetric_congruence(q, d)

`Q diag(d) Qᵀ`, exactly symmetric.
"""
symmetric_congruence(q::Mat, d::Vec) = symmetrize((q .* d') * q')

"""As [`symmetric_congruence`](@ref), with each entry in the fixed lane order."""
symmetric_congruence_lane(q::Mat, d::Vec) = mirror_lower!(cross_product(Matrix((q .* d')'), Matrix(q')))

# ------------------------------------------------------------------------------------------- skew matrices

"""
    skew_part(a)

`½(A − Aᵀ)`, exactly skew-symmetric with a zero diagonal.
"""
function skew_part(a::Mat)
    n = LinearAlgebra.checksquare(a)
    s = zeros(n, n)
    @inbounds for j in 1:n, i in 1:j-1
        x = 0.5 * (a[i, j] - a[j, i])
        s[i, j] = x
        s[j, i] = -x
    end
    return s
end

"""
    wedge_matrix(u, v)

`u vᵀ − v uᵀ`, the coefficient matrix of the bivector `u ∧ v`.
"""
wedge_matrix(u::Vec, v::Vec) = u * v' - v * u'

"""
    is_near_skew_symmetric(a, relative_tolerance)

True if `a` is finite and `|a + aᵀ|` is at most the tolerance times the largest entry.
"""
function is_near_skew_symmetric(a::Mat, relative_tolerance::Real)
    size(a, 1) == size(a, 2) || return false
    m = max_abs(a)
    isfinite(m) || return false
    m == 0.0 && return true
    return all(abs(a[i, j] + a[j, i]) <= relative_tolerance * m for j in axes(a, 2) for i in 1:j)
end

# ------------------------------------------------------------------------------------------ norms and sums

"""Largest absolute value of the entries (0 for an empty array, NaN if an entry is NaN)."""
max_abs(a) = isempty(a) ? 0.0 : Float64(maximum(abs, a))

"""Euclidean norms of the columns."""
column_norms(a::Mat) = [norm(view(a, :, j)) for j in axes(a, 2)]

"""Largest row sum of absolute values (0 for an empty matrix)."""
inf_norm(a::Mat) = isempty(a) ? 0.0 : opnorm(a, Inf)

"""
    neumaier_sum(values)

Compensated sum.
"""
function neumaier_sum(values)
    s = 0.0
    c = 0.0
    for v in values
        t = s + v
        c += abs(s) >= abs(v) ? (s - t) + v : (v - t) + s
        s = t
    end
    return s + c
end

# One step of a compensated sum: add x (with its known error xe) to s, and collect the rounding error in c.
@inline function accumulate_compensated(s, c, x, xe)
    t = s + x
    z = t - s
    return t, c + ((s - (t - z)) + (x - z) + xe)
end

"""
    dot2(a, b)

Compensated dot product (Ogita, Rump, Oishi): as accurate as if it were computed with twice the precision.
"""
function dot2(a, b)
    length(a) == length(b) || throw(DimensionMismatch("lengths differ"))
    s = c = 0.0
    @inbounds for i in eachindex(a, b)
        p = a[i] * b[i]
        s, c = accumulate_compensated(s, c, p, fma(a[i], b[i], -p))
    end
    return s + c
end

"""
    diagonal_dot2(a, b, d)

Compensated `Σ aᵢ dᵢ bᵢ`, for `dᵢ` in {-1, 0, 1}.
"""
function diagonal_dot2(a::Vec, b::Vec, d::Vec)
    s = c = 0.0
    @inbounds for i in eachindex(a, b, d)
        db = d[i] * b[i]
        p = a[i] * db
        s, c = accumulate_compensated(s, c, p, fma(a[i], db, -p))
    end
    return s + c
end

"""
    diagonal_distance_squared2(a, b, d)

Compensated `Σ dᵢ (aᵢ − bᵢ)²`, for `dᵢ` in {-1, 0, 1}. The rounding errors of the differences are included.
"""
function diagonal_distance_squared2(a::Vec, b::Vec, d::Vec)
    s = c = 0.0
    @inbounds for i in eachindex(a, b, d)
        d[i] == 0.0 && continue
        x, xe = two_sum(a[i], -b[i])
        sq = x * x
        sqe = fma(x, x, -sq) + 2.0 * x * xe
        d[i] < 0.0 && ((sq, sqe) = (-sq, -sqe))
        s, c = accumulate_compensated(s, c, sq, sqe)
    end
    return s + c
end

"""`(s, e)` with `s + e == a + b` exactly and `s` the rounded sum."""
@inline function two_sum(a::Float64, b::Float64)
    s = a + b
    z = s - a
    return s, (a - (s - z)) + (b - z)
end

"""`(p, e)` with `p + e == a * b` exactly and `p` the rounded product."""
@inline function two_product(a::Float64, b::Float64)
    p = a * b
    return p, fma(a, b, -p)
end

"""`a d − b²` with the rounding errors of both products included."""
function determinant_2x2_symmetric(a::Float64, d::Float64, b::Float64)
    w = b * b
    return fma(a, d, -w) + fma(-b, b, w)
end

"""
    negative_half_trace_of_product(a, b)

Compensated `−½ tr(A B)`.
"""
function negative_half_trace_of_product(a::Mat, b::Mat)
    s = c = 0.0
    @inbounds for j in axes(a, 2), i in axes(a, 1)
        x, y = a[i, j], b[j, i]
        p = x * y
        e = fma(x, y, -p)
        s, c = accumulate_compensated(s, c, p, isfinite(e) ? e : 0.0)
    end
    return -0.5 * (s + c)
end

# ----------------------------------------------------------------------------------------- scalar functions

"""`sin(x)/x`, with the value 1 at 0. (Base's `sinc` uses `πx`.)"""
unnormalized_sinc(x::Float64) = x == 0.0 ? 1.0 : sin(x) / x

"""`sinh(x)/x`, with the value 1 at 0."""
sinhc(x::Float64) = x == 0.0 ? 1.0 : sinh(x) / x

"""True if the reverse of a blade of grade `k` is its negative, that is for `k mod 4` in {2, 3}."""
reverse_is_negative_of_grade(k::Integer) = mod(k, 4) >= 2

"""Integer sign of a number."""
isign(x::Real) = x > 0 ? 1 : x < 0 ? -1 : 0

# ------------------------------------------------------------------------------ factorisations from LAPACK

"""
    eigh(a) -> (values, vectors)

Eigenvalues in ascending order and orthonormal eigenvectors of a symmetric matrix. Reads the lower triangle.
"""
function eigh(a::Mat)
    isempty(a) && return Float64[], zeros(0, 0)
    LinearAlgebra.LAPACK.chkfinite(a)
    w, v = LinearAlgebra.LAPACK.syevd!('V', 'L', Matrix{Float64}(a))
    return w, v
end

"""Eigenvalues of a symmetric matrix in ascending order."""
eigvalsh(a::Mat) = eigh(a)[1]

"""Householder QR as `(Q, R)` with an `n × min(n, k)` matrix Q."""
function thin_qr(a::Mat)
    f = qr(a)
    return Matrix(f.Q), Matrix(f.R)
end

"""
    positive_qr(a) -> (q, r)

Thin QR factorisation with a non-negative diagonal of R.
"""
function positive_qr(a::Mat)
    q, r = thin_qr(a)
    for i in 1:min(size(r)...)
        if r[i, i] < 0.0
            @views q[:, i] .*= -1.0
            @views r[i, :] .*= -1.0
        end
    end
    return q, r
end

"""Singular values; an empty vector for an empty matrix."""
singular_values(a::Mat) = isempty(a) ? Float64[] : svdvals(a)

"""
    minimum_norm_solution(a, b)

Least-squares solution of `a x ≈ b` with the smallest norm.
"""
function minimum_norm_solution(a::Mat, b)
    f = svd(a)
    cut = eps() * max(size(a)...) * (isempty(f.S) ? 0.0 : f.S[1])
    r = count(>(cut), f.S)
    return @views f.V[:, 1:r] * ((f.U[:, 1:r]' * b) ./ f.S[1:r])
end
