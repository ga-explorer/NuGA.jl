# Symmetric bilinear forms on ℝⁿ, the metric of a geometric algebra of fixed dimension.

"""Counts of the positive, negative and zero eigenvalues of a metric."""
const Signature = @NamedTuple{p::Int, q::Int, r::Int}

"""
    QuadraticForm(M, tolerances = nothing)

A real vector space with the symmetric bilinear form `B(u, v) = uᵀ M v`. Any symmetric matrix is allowed: definite,
indefinite, degenerate or not diagonal. The spaces of NuGA offer much more for blades and isometries; a form only holds
what the multivectors need.

The constructors of the named metrics take the type first: `euclidean(QuadraticForm, 3)`,
`from_signature(QuadraticForm, 3, 1, 0)`, `minkowski(QuadraticForm, 4)`.
"""
struct QuadraticForm
    metric::Matrix{Float64}
    tolerances::Tolerances
    signature::Signature
    is_diagonal::Bool
end

function QuadraticForm(metric::AbstractMatrix{<:Real}, tol = nothing)
    n = size(metric, 1)
    size(metric, 2) == n || throw(DimensionMismatch("The metric must be a square matrix, not $(size(metric))."))
    # The defaults of a form grow slowly with the dimension.
    t = tol === nothing ? Tolerances(; dimensions = n, zero = 1e-12max(1, n), equivalence = 1e-10max(1, n)) : NuGA.make_tolerances(n, tol)
    m = Matrix{Float64}(metric)
    all(isfinite, m) || throw(ArgumentError("The metric contains NaN or infinity."))
    scale = max(1.0, NuGA.max_abs(m))
    NuGA.max_abs(m - m') <= t.equivalence * scale || throw(ArgumentError("The metric matrix must be symmetric."))
    m = 0.5 .* (m .+ m')  # without the asymmetry of rounding errors
    diagonal = isdiag(m)
    λ = diagonal ? diag(m) : NuGA.eigvalsh(m)
    cut = t.zero * scale
    s = Signature((count(>(cut), λ), count(<(-cut), λ), count(x -> abs(x) <= cut, λ)))
    return QuadraticForm(m, t, s, diagonal)
end

"""A form with the metric `diag(d)`."""
diagonal_form(d, tol = nothing) = QuadraticForm(diagm(as_vector(d)), tol)

function from_signature(::Type{QuadraticForm}, p::Integer, q::Integer = 0, r::Integer = 0)
    min(p, q, r) >= 0 || throw(ArgumentError("The counts of a signature must not be negative."))
    return diagonal_form([ones(p); fill(-1.0, q); zeros(r)])
end
euclidean(::Type{QuadraticForm}, n::Integer) = from_signature(QuadraticForm, n)
anti_euclidean(::Type{QuadraticForm}, n::Integer) = from_signature(QuadraticForm, 0, n)
semi_euclidean(::Type{QuadraticForm}, p::Integer, q::Integer) = from_signature(QuadraticForm, p, q)
minkowski(::Type{QuadraticForm}, n::Integer) = from_signature(QuadraticForm, positive_count(n) - 1, 1)
galilean(::Type{QuadraticForm}, n::Integer) = from_signature(QuadraticForm, positive_count(n) - 1, 0, 1)
lorentzian(::Type{QuadraticForm}, n::Integer) = diagonal_form([1.0; fill(-1.0, positive_count(n) - 1)])
positive_count(n::Integer) = n >= 1 ? n : throw(ArgumentError("The dimension must be at least 1."))

# ------------------------------------------------------------------------------------------------- properties

dimensions(f::QuadraticForm) = size(f.metric, 1)
tolerances(f::QuadraticForm) = f.tolerances
metric_matrix(f::QuadraticForm) = copy(f.metric)
signature(f::QuadraticForm) = f.signature
is_diagonal(f::QuadraticForm) = f.is_diagonal
is_degenerate(f::QuadraticForm) = f.signature.r > 0
is_euclidean(f::QuadraticForm) = f.is_diagonal && all(==(1.0), diag(f.metric))
is_positive_definite(f::QuadraticForm) = f.signature.p == dimensions(f)
is_minkowski(f::QuadraticForm) = dimensions(f) >= 2 && f.signature.q == 1 && f.signature.r == 0

Base.:(==)(a::QuadraticForm, b::QuadraticForm) = a.metric == b.metric
Base.hash(f::QuadraticForm, h::UInt) = hash(f.metric, hash(:QuadraticForm, h))
Base.broadcastable(f::QuadraticForm) = Ref(f)
Base.show(io::IO, f::QuadraticForm) =
    f.is_diagonal ? print(io, "diagonal_form(", diag(f.metric), ")") : print(io, "QuadraticForm(", f.metric, ")")

# --------------------------------------------------------------------------------------------- bilinear form

inner_product(f::QuadraticForm, u, v) = dot(as_vector(u, dimensions(f)), f.metric, as_vector(v, dimensions(f)))
norm_squared(f::QuadraticForm, v) = inner_product(f, v, v)
LinearAlgebra.norm(f::QuadraticForm, v) = sqrt(abs(norm_squared(f, v)))
distance_squared(f::QuadraticForm, u, v) = norm_squared(f, as_vector(u, dimensions(f)) - as_vector(v, dimensions(f)))
distance(f::QuadraticForm, u, v) = sqrt(abs(distance_squared(f, u, v)))
get_metric_weighted_vector(f::QuadraticForm, v) = f.metric * as_vector(v, dimensions(f))

# Zero relative to the size of v and of the metric. The zero vector counts as null, as in the C# library.
function is_null_vector(f::QuadraticForm, v)
    x = as_vector(v, dimensions(f))
    e2 = dot(x, x)
    e2 <= f.tolerances.zero^2 && return true
    return abs(norm_squared(f, x)) <= f.tolerances.equivalence * max(1.0, NuGA.max_abs(f.metric)) * e2
end

function get_metric_gram_matrix(f::QuadraticForm, frame)
    b = as_matrix(frame, dimensions(f))
    g = b' * f.metric * b
    return 0.5 .* (g .+ g')
end

# F (Fᵀ M F)⁺: the columns fⁱ satisfy B(fⁱ, f_j) = δᵢⱼ if the span is not degenerate.
get_reciprocal_frame(f::QuadraticForm, frame) =
    as_matrix(frame, dimensions(f)) * pinv(Symmetric(get_metric_gram_matrix(f, frame)); rtol = f.tolerances.zero)

function basis_vector(f::QuadraticForm, i::Integer)
    1 <= i <= dimensions(f) || throw(BoundsError(1:dimensions(f), i))
    return eye(dimensions(f))[:, i]
end
