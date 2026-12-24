# Canonical spaces: M = diag(η) with η in {1, -1, 0}. All kernels for isometries work in these coordinates.

"""
    CanonicalQuadraticSpace(eta, tolerances = nothing)

Space with the metric matrix `diag(eta)`. The entries of `eta` must be 1, -1 or 0; use
[`SylvesterQuadraticSpace`](@ref) for other diagonals.

Named signatures: [`euclidean`](@ref), [`anti_euclidean`](@ref), [`semi_euclidean`](@ref), [`minkowski`](@ref),
[`lorentzian`](@ref), [`galilean`](@ref), [`from_signature`](@ref) and [`witt`](@ref).

```jldoctest
julia> signature(CanonicalQuadraticSpace([1, 1, -1]))
(2, 1, 0)
```
"""
struct CanonicalQuadraticSpace <: QuadraticSpace
    eta::Vector{Float64}
    tolerances::Tolerances
    metric::Matrix{Float64}
    function CanonicalQuadraticSpace(eta, tolerances = nothing)
        e = copy(as_vector(eta))
        isempty(e) && throw(ArgumentError("A space needs at least one dimension."))
        all(in((1.0, -1.0, 0.0)), e) || throw(ArgumentError(
            "The entries of a canonical metric must be 1, -1 or 0; use SylvesterQuadraticSpace for other metrics."))
        t = make_tolerances(length(e), tolerances)
        is_valid(t) || throw(ArgumentError("The tolerances must be finite and positive."))
        return new(e .+ 0.0, t, diagm(e))
    end
end

# ---------------------------------------------------------------------------------------- named signatures

"""
    euclidean(T = CanonicalQuadraticSpace, n, tolerances = nothing)

Space of type `T` with the signature `(n, 0)`.
"""
euclidean(::Type{CanonicalQuadraticSpace}, n::Integer, tol = nothing) = CanonicalQuadraticSpace(ones(n), tol)

"""
    anti_euclidean(T = CanonicalQuadraticSpace, n, tolerances = nothing)

Space of type `T` with the signature `(0, n)`.
"""
anti_euclidean(::Type{CanonicalQuadraticSpace}, n::Integer, tol = nothing) = CanonicalQuadraticSpace(-ones(n), tol)

"""
    from_signature(T = CanonicalQuadraticSpace, p, q, r = 0; tolerances = nothing)

Space of type `T` with p positive, q negative and r zero squares, in this order.
"""
function from_signature(::Type{CanonicalQuadraticSpace}, p::Integer, q::Integer, r::Integer = 0; tolerances = nothing)
    min(p, q, r) >= 0 || throw(ArgumentError("The numbers of a signature must not be negative."))
    return CanonicalQuadraticSpace([ones(p); -ones(q); zeros(r)], tolerances)
end

"""
    semi_euclidean(T = CanonicalQuadraticSpace, p, q, tolerances = nothing)

Indefinite, non-degenerate space of type `T` with `p, q ≥ 1`.
"""
function semi_euclidean(::Type{T}, p::Integer, q::Integer, tolerances = nothing) where {T<:QuadraticSpace}
    min(p, q) >= 1 || throw(ArgumentError("p and q must be at least 1; use euclidean or anti_euclidean instead."))
    return from_signature(T, p, q; tolerances)
end

"""
    minkowski(T = CanonicalQuadraticSpace, n, tolerances = nothing)

Space of type `T` with the signature `(n − 1, 1)`. In canonical spaces the last basis vector has the square -1.
"""
minkowski(::Type{T}, n::Integer, tolerances = nothing) where {T<:QuadraticSpace} = from_signature(T, n - 1, 1; tolerances)

"""
    lorentzian(T = CanonicalQuadraticSpace, n, tolerances = nothing)

Space of type `T` with the signature `(1, n − 1)`.
"""
lorentzian(::Type{T}, n::Integer, tolerances = nothing) where {T<:QuadraticSpace} = from_signature(T, 1, n - 1; tolerances)

"""
    galilean(T = CanonicalQuadraticSpace, n, tolerances = nothing)

Degenerate space of type `T` with the signature `(n − 1, 0, 1)`.
"""
galilean(::Type{T}, n::Integer, tolerances = nothing) where {T<:QuadraticSpace} = from_signature(T, n - 1, 0, 1; tolerances)

"""
    witt(p, q, r = 0; tolerances = nothing)

Canonical space in the order of the Witt basis: `min(p, q)` pairs `(1, -1)`, then the remaining squares of one sign, then
r zeros.
"""
function witt(p::Integer, q::Integer, r::Integer = 0; tolerances = nothing)
    min(p, q, r) >= 0 || throw(ArgumentError("The numbers of a signature must not be negative."))
    m = min(p, q)
    return CanonicalQuadraticSpace([repeat([1.0, -1.0], m); ones(p - m); -ones(q - m); zeros(r)], tolerances)
end

# The canonical family is the default.
for f in (:euclidean, :anti_euclidean, :semi_euclidean, :minkowski, :lorentzian, :galilean)
    @eval $f(args...) = $f(CanonicalQuadraticSpace, args...)
end
from_signature(p::Integer, q::Integer, r::Integer = 0; tolerances = nothing) =
    from_signature(CanonicalQuadraticSpace, p, q, r; tolerances)

# ----------------------------------------------------------------------------------------------- interface

canonical_space(s::CanonicalQuadraticSpace) = s
map_to_canonical(s::CanonicalQuadraticSpace, x) = copy(check_rows(s, x))
map_from_canonical(s::CanonicalQuadraticSpace, x) = copy(check_rows(s, x))
map_covector_to_canonical(s::CanonicalQuadraticSpace, x) = copy(check_rows(s, x))
map_covector_from_canonical(s::CanonicalQuadraticSpace, x) = copy(check_rows(s, x))
map_operator_to_canonical(s::CanonicalQuadraticSpace, a) = copy(check_square(s, a))
map_operator_from_canonical(s::CanonicalQuadraticSpace, a) = copy(check_square(s, a))
metric_matrix(s::CanonicalQuadraticSpace) = s.metric
metric_matrix_inverse(s::CanonicalQuadraticSpace) = s.metric
get_metric_matrix_diagonal(s::CanonicalQuadraticSpace) = copy(s.eta)
apply_metric(s::CanonicalQuadraticSpace, x::AbstractVecOrMat) = x .* s.eta .+ 0.0

# A vector or a matrix with the right number of rows
check_rows(s::Space, x::AbstractVector) = check_vector(s, x)
check_rows(s::Space, x::AbstractMatrix) = check_columns(s, x)

function inner_product(s::CanonicalQuadraticSpace, u, v)
    a, b = check_vector(s, u), check_vector(s, v)
    return is_definite(s) ? diagonal_dot(a, b, s.eta) : diagonal_dot2(a, b, s.eta)
end

function distance_squared(s::CanonicalQuadraticSpace, u, v)
    a, b = check_vector(s, u), check_vector(s, v)
    is_definite(s) || return diagonal_distance_squared2(a, b, s.eta)
    w = a - b
    return diagonal_dot(w, w, s.eta)
end

Base.show(io::IO, s::CanonicalQuadraticSpace) = print(io, "CanonicalQuadraticSpace(", Int.(s.eta), ")")

# ---------------------------------------------------------------------------------- generators and isometries

function bivector_coefficients_from_isometry_generator_matrix(s::CanonicalQuadraticSpace, generator)
    l = check_square(s, generator)
    eta, n = s.eta, dimensions(s)
    c = zeros(n, n)
    for j in 1:n, i in 1:j-1
        # Both entries (i, j) and (j, i) determine C[i, j], unless one of the two basis vectors is null.
        x, y = eta[j] * l[i, j], -eta[i] * l[j, i]
        c[i, j] = eta[i] != 0.0 && eta[j] != 0.0 ? 0.5 * (x + y) : x + y
        c[j, i] = -c[i, j]
    end
    return c
end

# The nearest matrix L with diag(η) L skew. Columns of null basis vectors become zero, their rows are free.
function project_generator(s::CanonicalQuadraticSpace, generator::Mat)
    l = Matrix{Float64}(generator)
    eta = s.eta
    for j in eachindex(eta)
        if eta[j] == 0.0
            l[:, j] .= 0.0
            continue
        end
        l[j, j] = 0.0
        for i in j+1:length(eta)
            eta[i] == 0.0 && continue
            x = 0.5 * (l[i, j] * eta[i] - l[j, i] * eta[j])
            l[i, j], l[j, i] = x * eta[i], -x * eta[j]
        end
    end
    return l
end

function exp_of_isometry_generator(s::CanonicalQuadraticSpace, generator)
    l = project_generator(s, check_square(s, generator))
    return is_definite(s) ? exp_of_skew_symmetric(l) : general_exp(l)
end

function bivector_isometry_generator_matrix_from_rotor_matrix(s::CanonicalQuadraticSpace, rotor)
    r = check_square(s, rotor)
    is_definite(s) && return log_of_orthogonal(r)
    is_degenerate(s) && return log_of_radical_fixing_isometry(s, r)
    eta = s.eta
    skew = 0.5 * (r - (eta * eta') .* r')
    l = log_of_small_isometry(skew, r)
    l === nothing && (l = log_of_plane_isometry(skew, r))
    l === nothing && (l = real_matrix_logarithm(r))
    return 0.5 * (l - (eta * eta') .* l')
end

# The logarithm of the triangular Schur factor is used because `log(::Matrix)` of Julia 1.10 has errors of about 1e-3 for some
# matrices near the identity.
function real_matrix_logarithm(r::Mat)
    f = schur(ComplexF64.(r))
    l = f.Z * log(UpperTriangular(f.T)) * f.Z'
    all(isfinite, l) || throw(GeometryError("The logarithm of the isometry is not finite."))
    max_abs(imag(l)) <= 1e-8 * max(1.0, norm(l)) ||
        throw(GeometryError("The isometry has no real logarithm that is a bivector."))
    return Matrix{Float64}(real(l))
end

# R = [K 0; W 1] in a basis (regular, radical) has the logarithm [k 0; ℓ 0], where ℓ φ(k) = W with φ(k) = ∫₀¹ exp(t k) dt.
function log_of_radical_fixing_isometry(s::CanonicalQuadraticSpace, r::Mat)
    n = dimensions(s)
    regular, radical = findall(!iszero, s.eta), findall(iszero, s.eta)
    max_abs(r[:, radical] - eye(n)[:, radical]) <= metric_check_tolerance(s) * max(1.0, norm(r)) || throw(GeometryError(
        "The isometry does not fix the radical (null) subspace pointwise; it has no bivector logarithm."))
    result = zeros(n, n)
    isempty(regular) && return result
    k = bivector_isometry_generator_matrix_from_rotor_matrix(
        CanonicalQuadraticSpace(s.eta[regular], s.tolerances), r[regular, regular])
    result[regular, regular] = k
    w = r[radical, regular]
    if any(!iszero, w)
        m = length(regular)
        phi = general_exp([k eye(m); zeros(m, 2m)])[1:m, m+1:2m]
        result[radical, regular] = w / phi
    end
    return result
end

minor_determinant(a::Mat, indices) = isempty(indices) ? 1.0 : det(a[indices, indices])

function is_isometry_in_exp_image(s::CanonicalQuadraticSpace, isometry)
    n = dimensions(s)
    a = as_matrix(isometry)
    size(a) == (n, n) && all(isfinite, a) || return false
    tol = metric_check_tolerance(s)
    for r in findall(iszero, s.eta)
        delta = a[:, r]
        delta[r] -= 1.0
        norm(delta) <= tol * max(1.0, norm(view(a, :, r))) || return false
    end
    # Identity component: the determinants on the positive and on the negative basis vectors are both positive.
    positive, negative = findall(>(0), s.eta), findall(<(0), s.eta)
    minor_determinant(a, positive) > 0.0 && minor_determinant(a, negative) > 0.0 || return false
    return isempty(positive) || isempty(negative) || has_paired_negative_eigenvalues(s, a)
end

# A real logarithm exists only if each negative eigenvalue has an even number of Jordan blocks. The test counts equal
# eigenvalues, and widens its tolerance for defective ones, which split by about the cube root of the rounding error.
function has_paired_negative_eigenvalues(s::CanonicalQuadraticSpace, a::Mat)
    t, _ = real_schur(a)
    negatives = Float64[]
    off_block_sq = 0.0
    k = 1
    for m in elementary_block_sizes(t)
        off_block_sq += sum(abs2, view(t, k:k+m-1, k+m:size(t, 1)))
        for l in eigvals(t[k:k+m-1, k:k+m-1])
            l == 0 && return false
            isreal(l) && real(l) < 0.0 && push!(negatives, real(l))
        end
        k += m
    end
    sort!(negatives)
    defect = 4.0 * cbrt(eps() * norm(a) * off_block_sq)
    start = 1
    while start <= length(negatives)
        stop = start
        while stop < length(negatives) &&
              negatives[stop+1] - negatives[stop] <= max(s.tolerances.geometric * max(1.0, abs(negatives[stop+1])), defect)
            stop += 1
        end
        isodd(stop - start + 1) && return false
        start = stop + 1
    end
    return true
end

get_reflection_normals(s::CanonicalQuadraticSpace, a) =
    columns(factorize_isometry_into_reflections(check_square(s, a), s.eta, s.tolerances.zero), dimensions(s))

random_orthonormal_matrix(s::CanonicalQuadraticSpace, rng::AbstractRNG = default_rng()) =
    exp_of_isometry_generator(s, random_bivector_isometry_generator_matrix(s, rng))
