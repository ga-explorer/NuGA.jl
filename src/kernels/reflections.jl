# Factorisation of a metric isometry into the smallest number of reflections.
#
# Every space uses this kernel. It works in canonical coordinates, where the metric is M = diag(η) with entries ±1 and 0, and
# it returns normals with A = H(n₁) H(n₂) ….
#
# How many reflections are needed. Let r = rank(A − I), and let d be the dimension of the part of im(A − I) that lies in the
# radical of the metric. The smallest number of reflections is r + d, or r + d + 2 if A ≠ I and the span of the normals is
# totally isotropic. For a non-degenerate metric d = 0, and this is Scherk's theorem, the sharp form of the Cartan–Dieudonné
# theorem. The minimum is at most the dimension n, with one exception: a translation along a null direction in the
# signature (1, 1, 1) needs 4 reflections, with n = 3.
#
# Algorithm.
# 1. Elimination. The normal A e_j − e_j maps A e_j to e_j and lowers the rank of A − I by one. The column with the best pivot
#    is used in each step. This is always sufficient for a definite metric.
# 2. Schur form. If a pivot is almost null, the kernel uses A = I − U S⁻¹ Uᵀ M, where U is an orthonormal basis of the span of the
#    normals and S + Sᵀ = Uᵀ M U. A basis in which S is triangular consists of reflection normals. The real Schur form gives such
#    a basis up to 2×2 blocks, and each block is split into two normals.
# 3. Two more reflections. If the map cannot be reproduced accurately, or if S is skew, one reflection in a basis vector is
#    split off first. This is only done while the number of reflections stays at most n.
#
# The product of the normals is compared with A before a result of an indefinite or degenerate metric is accepted.

const MIXING_TRIES = 12
const MAX_SPLIT_VECTORS = 8
const Normals = Vector{Vector{Float64}}

"""Largest entry of `|H(n₁) H(n₂) … − A|`."""
function product_error(normals::Normals, eta::Vec, a::Mat)
    p = eye(length(eta))
    for v in Iterators.reverse(normals)
        c = v .* eta
        q = dot(c, v)
        q == 0.0 && return Inf
        p -= v * ((2.0 / q) * (c' * p))
    end
    e = max_abs(p - a)
    return isfinite(e) ? e : Inf
end

# Pivoted reduction to the identity with one reflection per step; `a` is overwritten. Returns nothing if the best pivot is
# almost null, that is, if |⟨n, n⟩| < min_quality·‖n‖².
function eliminate!(a::Matrix{Float64}, eta::Vec, tolerance::Real, min_quality::Real)
    n = length(eta)
    active = findall(!iszero, eta)
    radical = findall(iszero, eta)
    normals = Normals()
    while !isempty(active)
        m = length(active)
        e = eta[active]
        rows = [active; radical]
        s = a[rows, active]
        head = [s[j, j] for j in 1:m]
        squares = s .^ 2
        for j in 1:m
            squares[j, j] = 0.0
        end
        tail_euclid = vec(sum(squares; dims = 1))
        tail_metric = squares[1:m, :]' * e
        # a_jj − 1, without cancellation for a_jj near 1: η_j (a_jj² − 1) = −tail_metric.
        d = [head[j] > 0.0 ? -e[j] * tail_metric[j] / (head[j] + 1.0) : head[j] - 1.0 for j in 1:m]
        q = e .* d .^ 2 .+ tail_metric
        sizes = d .^ 2 .+ tail_euclid
        sqrt(maximum(sizes)) <= tolerance && return normals
        t = argmax([sizes[j] > tolerance^2 ? q[j]^2 / sizes[j] : 0.0 for j in 1:m])
        if q[t] == 0 || !(abs(q[t]) >= min_quality * sizes[t])
            # What is left may be a translation x + z ⟨w, x⟩, which is a product of two reflections.
            rest = sizes .- vec(sum(view(squares, m+1:length(rows), :); dims = 1))
            if length(radical) == 1 && maximum(rest) <= tolerance^2
                w = zeros(n)
                w[active] = s[m+1, :] .* e
                qw = dot(w, eta .* w)
                if abs(qw) >= min_quality * dot(w, w)
                    scale = 1.0 / sqrt(abs(qw))
                    first, second = w * scale, w * scale
                    first[radical[1]] = 0.25 * qw * scale
                    second[radical[1]] = -0.25 * qw * scale
                    return push!(normals, first, second)
                end
            end
            return nothing
        end
        j = active[t]
        v = zeros(n)
        v[rows] = s[:, t]
        v[j] = d[t]
        v ./= sqrt(abs(q[t]))
        overlap = (v[active] .* e)' * s[1:m, :]
        a[rows, active] = s - v[rows] * (copysign(2.0, q[t]) * overlap)
        a[:, j] .= 0.0
        a[j, :] .= 0.0
        a[j, j] = 1.0
        push!(normals, v)
        deleteat!(active, t)
    end
    return normals
end

# The matrix E with A = I − E M whose row space and column space are both the span of the normals.
#
# For a non-degenerate metric it is (I − A) M. The radical columns of E are not determined by A. They follow from the
# extension of A to an isometry of a larger, non-degenerate space. The free skew part of that extension is chosen so that the
# rank of E is as small as possible.
function wall_matrix(a::Mat, eta::Vec, tolerance::Real)
    w = findall(!iszero, eta)
    z = findall(iszero, eta)
    e = eta[w]
    b = a[w, w]
    result = zeros(size(a))
    y = (I - b) .* e'
    result[w, w] = y
    if !isempty(z)
        c = a[z, w]
        ce = c .* e'
        g = b * ce'
        corner = 0.5 * (ce * c')
        if length(z) > 1 && any(!iszero, y)
            k = ce * (pinv(y; rtol = min(1.0, tolerance / opnorm(y))) * g)
            corner -= 0.5 * (k - k')
        end
        result[z, w] = -ce
        result[w, z] = g
        result[z, z] = corner
    end
    return result
end

# Columns c1, c2 with c2ᵀ S c1 = 0 for a 2×2 block S, chosen to keep |cᵀ S c|/‖c‖² large; nothing if S is skew.
function split_block(s::Mat)
    d = s[1, 1] * s[2, 2] - s[1, 2] * s[2, 1]
    v = eigh(0.5 * (s + s'))[2]
    v0, v1 = v[:, 1], v[:, 2]
    candidates = [v0, v1, [1.0, 0.0], [0.0, 1.0], (v0 + v1) / sqrt(2.0), (v0 - v1) / sqrt(2.0)]
    # The directions with ‖S c‖² = |det S| give two pivots of the same size.
    g, u = eigh(s' * s - abs(d) * I)
    if g[1] < 0.0 < g[2]
        x, y = sqrt(g[2]), sqrt(-g[1])
        h = hypot(x, y)
        push!(candidates, (x * u[:, 1] + y * u[:, 2]) / h, (x * u[:, 1] - y * u[:, 2]) / h)
    end
    best, chosen = 0.0, nothing
    for c in candidates
        sc = s * c
        pivot = abs(dot(c, sc))
        norm_sq = dot(sc, sc)
        quality = norm_sq > 0.0 ? min(pivot, abs(d) * pivot / norm_sq) : 0.0
        quality > best && ((best, chosen) = (quality, c))
    end
    chosen === nothing && return nothing
    sc = s * chosen
    return [chosen normalize([sc[2], -sc[1]])]
end

# Normals from the real Schur form of S, or of S⁻¹ if `is_inverse`; nothing if a block is skew.
function schur_normals(basis::Mat, matrix::Mat, is_inverse::Bool)
    t, q = real_schur(matrix)
    vectors = basis * q
    normals = Normals()
    i = 1
    for s in elementary_block_sizes(t)
        if s == 2
            block = t[i:i+1, i:i+1]
            c = split_block(is_inverse ? inv(block) : block)
            c === nothing && return nothing
            pair = vectors[:, i:i+1] * c
            push!(normals, pair[:, 1], pair[:, 2])
        else
            push!(normals, vectors[:, i])
        end
        i += s
    end
    return normals
end

# Keeps the most accurate factorisation found so far.
mutable struct ReflectionSearch
    const a::Matrix{Float64}
    const eta::Vector{Float64}
    const norm::Float64
    const accepted::Float64
    const weights::Vector{Float64}    # of the Euclidean norm, in the original scale of the radical coordinates
    normals::Union{Nothing,Normals}
    error::Float64
    has_null_normals::Bool
end

is_done(s::ReflectionSearch) = s.error <= s.accepted

offer!(::ReflectionSearch, ::Nothing) = nothing
function offer!(s::ReflectionSearch, normals::Normals)
    if any(v -> !(abs(dot(s.eta, v .^ 2)) > dot(s.weights, v .^ 2)), normals)
        s.has_null_normals = true
        return
    end
    e = product_error(normals, s.eta, s.a)
    e < s.error && ((s.normals, s.error) = (normals, e))
    return
end

prepend(prefix::Normals, normals::Normals) = [prefix; normals]
prepend(::Normals, ::Nothing) = nothing

# Offers `prefix` followed by the normals of b, if there are at most `limit` of them.
function add_schur!(search::ReflectionSearch, b::Mat, prefix::Normals, tolerance::Real, limit::Integer)
    eta = search.eta
    e = wall_matrix(b, eta, tolerance)
    f = svd(e)
    r = count(>(tolerance), f.S)
    r + length(prefix) > limit && return
    r == 0 && return offer!(search, copy(prefix))
    u = f.U[:, 1:r]
    s_inverse = u' * e * u
    try
        s = inv(s_inverse)
        # The symmetric part of S is known. Using it removes the errors that small rotation angles amplify.
        s = 0.5 * (s - s') + 0.5 * (u' * (eta .* u))
        for is_inverse in (search.norm > 2.0 ? (true, false) : (false, true))
            offer!(search, prepend(prefix, schur_normals(u, is_inverse ? s_inverse : s, is_inverse)))
            is_done(search) && return
        end
        r <= 2 && return
        # A skew block is mixed with the other blocks by splitting off a general normal first.
        rng = MersenneTwister(0)
        for _ in 1:MIXING_TRIES
            c = normalize(randn(rng, r))
            sc = s * c
            abs(dot(c, sc)) < 1e-3 / search.norm && continue
            y = svd(reshape(sc, 1, :); full = true).V[:, 2:end]
            offer!(search, prepend([prefix; [u * c]], schur_normals(u * y, y' * s * y, false)))
            is_done(search) && return
        end
    catch err
        err isa Union{SingularException,LinearAlgebra.LAPACKException,ArgumentError} || rethrow()
    end
    return
end

# Splits off a reflection in a basis vector, then factorises the rest.
function add_split!(search::ReflectionSearch, tolerance::Real, limit::Integer)
    for j in Iterators.take(findall(!iszero, search.eta), MAX_SPLIT_VECTORS)
        v = zeros(length(search.eta))
        v[j] = 1.0
        b = copy(search.a)
        b[j, :] .*= -1.0
        add_schur!(search, b, [v], tolerance, limit)
        is_done(search) && return
    end
end

"""
    factorize_isometry_into_reflections(a, eta, null_tolerance = 0.0) -> Vector{Vector{Float64}}

Normals `n₁, n₂, …` with `A = H(n₁) H(n₂) …` for an isometry A of the metric `diag(eta)`, whose entries are ±1 or 0.

The list has the smallest possible length, unless that would lose accuracy and a longer list with at most n normals does
not. It is longer than n only if no shorter list reproduces A to about `√ε·‖A‖`. Normals with `|⟨n, n⟩| ≤ null_tolerance·‖n‖²` are
not used, because similitudes reject them. Raises [`GeometryError`](@ref NuGA.GeometryError) if A does not fix the radical
pointwise or is not an isometry.
"""
function factorize_isometry_into_reflections(isometry::Mat, metric_diagonal::Vec, null_tolerance::Real = 0.0)
    a = Matrix{Float64}(isometry)
    eta = Vector{Float64}(metric_diagonal)
    n = length(eta)
    all(isfinite, a) || throw(ArgumentError("Matrix contains NaN or infinity."))
    sqrt_eps = sqrt(eps())
    regular = findall(!iszero, eta)
    radical = findall(iszero, eta)

    for j in radical
        deviation = a[:, j]
        deviation[j] -= 1.0
        norm(deviation) > sqrt_eps * max(1.0, norm(view(a, :, j))) && throw(GeometryError(
            "The isometry does not fix the radical (null) subspace pointwise; such maps are not products of reflections."))
    end
    isempty(regular) && return Normals()
    a[:, radical] .= 0.0
    for j in radical
        a[j, j] = 1.0
    end

    # Rescaling the radical coordinates is a symmetry of the metric. It keeps far translations well scaled.
    radical_scale = 1.0
    if !isempty(radical)
        radical_scale = max(1.0, max_abs(view(a, radical, regular)))
        a[radical, regular] ./= radical_scale
    end

    # The deviation of the columns from ⟨a_j, a_j⟩ = η_j measures the errors of the input.
    squares = a[:, regular] .^ 2
    size_a = max(1.0, sqrt(maximum(sum(squares; dims = 1))))
    defect = max_abs(squares' * eta - eta[regular])
    noise = 2.0 * sqrt(n) * defect / size_a
    tolerance = 8eps() * n * size_a + noise
    accepted_error = min((16eps() * n * size_a + 4.0 * noise) * size_a, 1e-2 * size_a)

    normals = eliminate!(copy(a), eta, tolerance, min(0.1, 1.0 / size_a))
    if normals === nothing || !(all(>(0.0), eta) || all(<(0.0), eta))
        weights = [null_tolerance * (x == 0.0 ? radical_scale^2 : 1.0) for x in eta]
        search = ReflectionSearch(a, eta, size_a, accepted_error, weights, nothing, Inf, false)
        offer!(search, normals)
        is_done(search) || add_schur!(search, a, Normals(), tolerance, n)
        is_done(search) || add_split!(search, tolerance, n)
        if !is_done(search) && !(search.error <= sqrt_eps * size_a)
            # Treat smaller deviations from the identity as zero, and only then allow more than n reflections.
            add_schur!(search, a, Normals(), sqrt_eps * size_a, n)
            search.error <= sqrt_eps * size_a || add_split!(search, tolerance, n + 2)
        end
        # For norms above 1e12 the rounding errors allow any result, so an error above 1% of the norm is never accepted.
        limit = min(1e-2 * size_a, max(1e-4 * size_a, 100.0 * accepted_error))
        if search.normals === nothing || !(search.error <= limit)
            size_a^2 * eps() > 1.0 && throw(GeometryError(
                "The condition number of the isometry (about $(round(size_a^2; sigdigits = 2))) exceeds 1/ε, " *
                "so it cannot be factorised into reflections in double precision."))
            search.normals === nothing && search.has_null_normals && throw(GeometryError(
                "A reflection normal of the isometry is null to working precision, for example because of a very long translation."))
            throw(GeometryError("The matrix is not an isometry of the metric."))
        end
        normals = search.normals
    end

    if radical_scale != 1.0
        for v in normals
            v[radical] .*= radical_scale
        end
    end
    return normals
end
