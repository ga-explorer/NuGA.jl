# Witt spaces: a basis of null pairs and a definite tail.

"""
    WittQuadraticSpace(p, q, tolerances = nothing)

Non-degenerate space of signature (p, q) in a Witt basis: `r = min(p, q)` pairs of null vectors with `⟨a, b⟩ = 1`, followed
by `|p − q|` vectors with the square 1 (if p > q) or -1.

The null pair (a, b) corresponds to the canonical vectors `e₊ = (a + b)/√2` and `e₋ = (a − b)/√2`. The canonical space has the
order (p positive, q negative).
"""
struct WittQuadraticSpace <: QuadraticSpace
    positive::Int
    negative::Int
    canonical::CanonicalQuadraticSpace
    metric::Matrix{Float64}
    function WittQuadraticSpace(p::Integer, q::Integer, tolerances = nothing)
        canonical = from_signature(p, q; tolerances)
        r = min(p, q)
        m = zeros(p + q, p + q)
        for i in 1:r
            m[2i-1, 2i] = m[2i, 2i-1] = 1.0
        end
        for i in 2r+1:p+q
            m[i, i] = p >= q ? 1.0 : -1.0
        end
        return new(p, q, canonical, m)
    end
end

euclidean(::Type{WittQuadraticSpace}, n::Integer, tol = nothing) = WittQuadraticSpace(n, 0, tol)
anti_euclidean(::Type{WittQuadraticSpace}, n::Integer, tol = nothing) = WittQuadraticSpace(0, n, tol)
function from_signature(::Type{WittQuadraticSpace}, p::Integer, q::Integer, r::Integer = 0; tolerances = nothing)
    r == 0 || throw(ArgumentError("A Witt space is not degenerate; use a canonical or Sylvester space for r > 0."))
    return WittQuadraticSpace(p, q, tolerances)
end

"""Number p of positive squares of the signature."""
positive_dimensions(s::WittQuadraticSpace) = s.positive
"""Number q of negative squares of the signature."""
negative_dimensions(s::WittQuadraticSpace) = s.negative
"""Number `min(p, q)` of null pairs of the Witt basis."""
null_pair_count(s::WittQuadraticSpace) = min(s.positive, s.negative)
"""Number `|p − q|` of basis vectors after the null pairs."""
tail_dimensions(s::WittQuadraticSpace) = abs(s.positive - s.negative)
"""Square (1 or -1) of the basis vectors after the null pairs."""
tail_sign(s::WittQuadraticSpace) = s.positive >= s.negative ? 1.0 : -1.0

canonical_space(s::WittQuadraticSpace) = s.canonical
metric_matrix(s::WittQuadraticSpace) = s.metric
metric_matrix_inverse(s::WittQuadraticSpace) = s.metric

# The coordinate map is orthogonal, so vectors and covectors transform in the same way.
function map_to_canonical(s::WittQuadraticSpace, vectors)
    x = check_rows(s, vectors)
    r, t = null_pair_count(s), tail_dimensions(s)
    y = zeros(size(x))
    for j in axes(x, 2)
        for i in 1:r
            a, b = x[2i-1, j], x[2i, j]
            y[i, j] = (a + b) * INV_SQRT2
            y[r+t+i, j] = (a - b) * INV_SQRT2
        end
        for i in 1:t
            y[r+i, j] = x[2r+i, j]
        end
    end
    return y
end

function map_from_canonical(s::WittQuadraticSpace, vectors)
    y = check_rows(s, vectors)
    r, t = null_pair_count(s), tail_dimensions(s)
    x = zeros(size(y))
    for j in axes(y, 2)
        for i in 1:r
            a, b = y[i, j], y[r+t+i, j]
            x[2i-1, j] = (a + b) * INV_SQRT2
            x[2i, j] = (a - b) * INV_SQRT2
        end
        for i in 1:t
            x[2r+i, j] = y[r+i, j]
        end
    end
    return x
end

map_covector_to_canonical(s::WittQuadraticSpace, x) = map_to_canonical(s, x)
map_covector_from_canonical(s::WittQuadraticSpace, x) = map_from_canonical(s, x)

# M swaps the two entries of each null pair and multiplies the tail by its sign.
function apply_metric(s::WittQuadraticSpace, x::AbstractVecOrMat)
    y = Array{Float64}(x)
    r, sign = null_pair_count(s), tail_sign(s)
    for j in axes(x, 2)
        for i in 1:r
            y[2i-1, j], y[2i, j] = x[2i, j], x[2i-1, j]
        end
        for i in 2r+1:size(x, 1)
            y[i, j] = sign * x[i, j]
        end
    end
    return y
end

is_diagonal(s::WittQuadraticSpace) = null_pair_count(s) == 0
is_canonical(s::WittQuadraticSpace) = is_diagonal(s)
is_minkowski(s::WittQuadraticSpace) = s.positive == 0 && s.negative == 1
is_galilean(::WittQuadraticSpace) = false

"""
    get_hadamard_matrix(space::WittQuadraticSpace)

Orthogonal matrix H with `x_witt = H x_canonical`, so that `M = H diag(η) Hᵀ`.
"""
get_hadamard_matrix(s::WittQuadraticSpace) = map_from_canonical(s, eye(dimensions(s)))

to_sylvester_space(s::WittQuadraticSpace, q = eye(dimensions(s))) =
    SylvesterQuadraticSpace(s.canonical, ones(dimensions(s)), as_matrix(q) * get_hadamard_matrix(s))

Base.show(io::IO, s::WittQuadraticSpace) = print(io, "WittQuadraticSpace(", s.positive, ", ", s.negative, ")")
