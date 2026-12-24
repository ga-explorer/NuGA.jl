# The spaces in which the checks run.

"""
    TestSpace

A space with its name, its exact metric matrix, and a frame F with `Fᵀ M F = diag(eta)`, which were made without the library.
"""
struct TestSpace{S<:Space}
    name::String
    space::S
    metric::Matrix{BigFloat}
    frame::Matrix{Float64}
    eta::Vector{Float64}
end
Base.show(io::IO, t::TestSpace) = print(io, t.name)
NuGA.dimensions(t::TestSpace) = length(t.eta)

TestSpace(name, s::CanonicalQuadraticSpace, eta) = TestSpace(name, s, Matrix(Diagonal(big_array(eta))), eye(length(eta)), Float64.(eta))

is_regular(t::TestSpace) = !any(iszero, t.eta)
is_definite_space(t::TestSpace) = all(==(t.eta[1]), t.eta) && is_regular(t)
is_euclidean_space(t::TestSpace) = is_euclidean(t.space)
metric_size(t::TestSpace) = Float64(norm(t.metric))

"""
    test_spaces(family, n; seed = 42)

The [`TestSpace`](@ref) list of a family (`"grassmann"`, `"euclidean"`, `"canonical"`, `"sylvester"` or `"witt"`) in dimension n.
"""
function test_spaces(family::AbstractString, n::Integer; seed::Integer = 42)
    rng = MersenneTwister(seed + n)
    family == "grassmann" && return [TestSpace("Grassmann", GrassmannSpace(n), eye_big(n), eye(n), ones(n))]
    family == "euclidean" && return [TestSpace("Euclidean", EuclideanQuadraticSpace(n), eye_big(n), eye(n), ones(n))]
    family == "canonical" && return canonical_test_spaces(rng, n)
    family == "sylvester" && return sylvester_test_spaces(rng, n)
    family == "witt" && return witt_test_spaces(n)
    throw(ArgumentError("Unknown family of spaces: $family."))
end
eye_big(n) = Matrix{BigFloat}(I, n, n)

function canonical_test_spaces(rng::AbstractRNG, n::Integer)
    result = [TestSpace("Euclidean", euclidean(n), ones(n)), TestSpace("AntiEuclidean", anti_euclidean(n), -ones(n))]
    n >= 3 || return [result; TestSpace("Hyperbolic plane", minkowski(n), [1.0, -1.0])]
    first_zero, one_zero, signs = ones(n), ones(n), rand(rng, [-1.0, 1.0], n)
    first_zero[1] = one_zero[rand(rng, 1:n)] = 0.0
    signs[randperm(rng, n)[1:2]] = [1.0, -1.0]
    append!(result, [
        TestSpace("Minkowski", minkowski(n), [ones(n - 1); -1.0]),
        TestSpace("Lorentzian", lorentzian(n), [1.0; -ones(n - 1)]),
        TestSpace("Galilean", galilean(n), [ones(n - 1); 0.0]),
        TestSpace("PGA-like (radical first)", CanonicalQuadraticSpace(first_zero), first_zero),
        TestSpace("Degenerate", CanonicalQuadraticSpace(one_zero), one_zero),
        TestSpace("Random Indefinite", CanonicalQuadraticSpace(signs), signs)])
    if n >= 4
        p, q = n ÷ 2, n - n ÷ 2
        eta = [repeat([1.0, -1.0], p); fill(-1.0, q - p)]
        push!(result, TestSpace("Witt-ordered($p,$q)", witt(p, q), eta))
        eta = shuffle(rng, [0.0; 1.0; -1.0; (n >= 5 ? rand(rng, [0.0, 1.0, -1.0]) : 1.0); rand(rng, [-1.0, 1.0], n - 4)])
        push!(result, TestSpace("Degenerate Indefinite", CanonicalQuadraticSpace(eta), eta))
    end
    return result
end

function witt_test_space(name, p::Integer, q::Integer)
    n, k, h = p + q, min(p, q), sqrt(0.5)
    metric, frame = zeros(n, n), eye(n)
    for i in 1:2:2k
        metric[i, i+1] = metric[i+1, i] = 1.0
        frame[i:i+1, i:i+1] = [h h; h -h]
    end
    for i in 2k+1:n
        metric[i, i] = p > q ? 1.0 : -1.0
    end
    eta = [repeat([1.0, -1.0], k); ones(p - k); -ones(q - k)]
    return TestSpace(name, WittQuadraticSpace(p, q), big_array(metric), frame, eta)
end

witt_test_spaces(n::Integer) = [
    witt_test_space(p == n ? "Euclidean" : q == n ? "AntiEuclidean" : "Witt($p,$q)", p, q)
    for p in n:-1:0 for q in (n - p,) if min(p, q) <= 1 || p == q || (n >= 5 && min(p, q) == 2) || (n >= 7 && q == 3)]

function random_orthogonal(rng::AbstractRNG, n::Integer)
    f = qr(randn(rng, n, n))
    return Matrix(f.Q) .* sign.(diag(f.R))'
end

# The space with the metric Q diag(λ) Qᵀ
function sylvester_test_space(name, q, lambda)
    m = big_array(q) * (big_array(lambda) .* big_array(q)')
    m = (m + m') / 2
    # The frame that is stored is not exactly orthogonal, so the reference is the rounded matrix that the library gets.
    metric = big_array(Float64.(m))
    frame = q ./ sqrt.([x == 0.0 ? 1.0 : abs(x) for x in lambda])'
    return TestSpace(name, SylvesterQuadraticSpace(Float64.(m)), metric, frame, sign.(lambda))
end

function sylvester_test_spaces(rng::AbstractRNG, n::Integer)
    scales(lo, hi) = exp.(log(lo) .+ log(hi / lo) .* rand(rng, n))
    frame() = random_orthogonal(rng, n)
    result = [
        sylvester_test_space("Euclidean", eye(n), ones(n)),
        sylvester_test_space("Rotated Euclidean (dense frame)", frame(), ones(n)),
        sylvester_test_space("Scaled Diagonal (positive definite)", eye(n), scales(0.25, 4.0)),
        sylvester_test_space("Dense Positive Definite", frame(), scales(0.25, 4.0)),
        sylvester_test_space("Dense Negative Definite", frame(), -scales(0.25, 4.0)),
        sylvester_test_space("Ill-Conditioned Positive Definite (condition 1e3)", frame(), 10.0 .^ range(-1.5, 1.5, n))]
    n >= 3 || return result
    minkowski_signs = [ones(n - 1); -1.0]
    append!(result, [
        sylvester_test_space("Dense Minkowski", frame(), minkowski_signs .* scales(0.25, 4.0)),
        sylvester_test_space("Permuted Minkowski", eye(n)[:, [2:n; 1]], minkowski_signs),
        sylvester_test_space("Dense Galilean", frame(), [ones(n - 1); 0.0] .* scales(0.25, 4.0)),
        sylvester_test_space("Ill-Conditioned Minkowski (condition 1e3)", frame(), minkowski_signs .* 10.0 .^ range(-1.5, 1.5, n)),
        sylvester_test_space("Small Minkowski (size 1e-2)", frame(), minkowski_signs .* scales(0.5e-2, 2e-2)),
        sylvester_test_space("Large Minkowski (size 1e2)", frame(), minkowski_signs .* scales(0.5e2, 2e2))])
    if n >= 4
        signs = [1.0; 1.0; -1.0; -1.0; ones(n - 4)]
        push!(result, sylvester_test_space("Dense Indefinite", frame(), signs .* scales(0.25, 4.0)),
              sylvester_test_space("Dense Degenerate Indefinite", frame(), [1.0; 1.0; -1.0; 0.0; ones(n - 4)] .* scales(0.25, 4.0)))
        conformal = eye(n)
        conformal[n-1:n, n-1:n] = [0.0 -1.0; -1.0 0.0]
        h = eye(n)
        h[n-1:n, n-1:n] = sqrt(0.5) * [1.0 1.0; -1.0 1.0]
        push!(result, TestSpace("Conformal Null Basis", SylvesterQuadraticSpace(conformal), big_array(conformal), h, minkowski_signs))
    end
    return result
end

# ----------------------------------------------------------------------------------------------- random data

random_coordinates(rng::AbstractRNG, sizes...) = 2.0 .* rand(rng, sizes...) .- 1.0

"""A vector whose square is not small compared with its coordinates in the pseudo-orthonormal frame."""
function random_normal(rng::AbstractRNG, t::TestSpace)
    while true
        x = random_coordinates(rng, dimensions(t))
        abs(sum(t.eta .* x .^ 2)) >= 0.3 * sum(abs2, x) > 0.03 && return t.frame * x
    end
end

"""k random normals. At most n normals are independent of each other."""
function random_normals(rng::AbstractRNG, t::TestSpace, k::Integer)
    k == 0 && return zeros(dimensions(t), 0)
    while true
        x = reduce(hcat, [random_normal(rng, t) for _ in 1:k])
        (k > dimensions(t) || cond(t.frame \ x) < 30) && return x
    end
end

orthonormal_frame(x) = Matrix(qr(x).Q)

"""A random blade of grade k whose Gram matrix is well conditioned."""
function random_blade(rng::AbstractRNG, t::TestSpace, k::Integer; regular::Bool = false)
    for _ in 1:10_000
        # Coordinates in the pseudo-orthonormal frame
        x = random_coordinates(rng, dimensions(t), k)
        w = rand(rng, [-1.0, 1.0]) * (0.5 + rand(rng))
        k == 0 && return scalar(t.space, w)
        cond(x) < 20 || continue
        gram = abs.(eigvals(Symmetric(x' * (t.eta .* x))))
        (!regular || minimum(gram) > 0.05 * opnorm(x)^2) && return subspace(t.space, orthonormal_frame(t.frame * x), w)
    end
    error("The space has no regular subspace of dimension $k.")
end
# The largest dimension of a regular subspace
regular_rank(t::TestSpace) = count(!iszero, t.eta)

function random_skew(rng::AbstractRNG, n::Integer, size::Real = 1.0)
    a = random_coordinates(rng, n, n)
    a = a - a'
    return a * (size / max(norm(a), floatmin()))
end

"""A random bivector whose generator has the size `size` in the pseudo-orthonormal frame."""
function random_test_bivector(rng::AbstractRNG, t::TestSpace, size::Real = 1.0)
    c = t.frame * random_skew(rng, dimensions(t), size) * t.frame'
    return bivector(t.space, 0.5 * (c - c'))
end
