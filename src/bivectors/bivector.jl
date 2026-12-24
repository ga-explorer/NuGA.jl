# Bivectors: elements of the Lie algebra of the isometries of a metric.

"""
    Bivector{S}

A bivector `B = Σ_{i<j} C_ij e_i ∧ e_j` of a space of type `S`, stored as the exactly skew-symmetric matrix C
([`coefficients_matrix`](@ref)). Its [`generator_matrix`](@ref) `L = C M` generates the isometries `exp(t L)`.

Create it with [`bivector`](@ref) and related factories. Operators: `+`, `-`, multiplication and division by numbers.
Aliases: `GrassmannBivector`, `EuclideanBivector`, `CanonicalBivector`, `SylvesterBivector`, `WittBivector`.
"""
struct Bivector{S<:Space}
    space::S
    coefficients::Matrix{Float64}
    generator::Matrix{Float64}
    planes::Base.RefValue{Union{Nothing,Vector{SkewPlane}}}      # computed at the first use
end

const GrassmannBivector = Bivector{GrassmannSpace}
const EuclideanBivector = Bivector{EuclideanQuadraticSpace}
const CanonicalBivector = Bivector{CanonicalQuadraticSpace}
const SylvesterBivector = Bivector{SylvesterQuadraticSpace}
const WittBivector = Bivector{WittQuadraticSpace}

# `c` must be exactly skew-symmetric.
function new_bivector(s::S, c::Matrix{Float64}) where {S<:Space}
    return Bivector{S}(s, c, bivector_isometry_generator_from_coefficients_matrix(s, c),
                       Ref{Union{Nothing,Vector{SkewPlane}}}(nothing))
end

"""
    bivector(space, C)

The bivector with the skew-symmetric coefficient matrix C.
"""
function bivector(s::Space, c)
    m = check_square(s, c)
    is_near_skew_symmetric(m, tolerances(s).equivalence) ||
        throw(ArgumentError("The coefficient matrix of a bivector must be finite and skew-symmetric."))
    return new_bivector(s, skew_part(m))
end
const bivector_from_coefficients_matrix = bivector

base_space(b::Bivector) = b.space
dimensions(b::Bivector) = dimensions(b.space)
tolerances(b::Bivector) = tolerances(b.space)
grade(::Bivector) = 2
Base.broadcastable(b::Bivector) = Ref(b)

"""
    coefficients_matrix(bivector)

The skew matrix C of `B = Σ_{i<j} C_ij e_i ∧ e_j`. Do not modify the result.
"""
coefficients_matrix(b::Bivector) = b.coefficients

"""
    generator_matrix(bivector)

The metric-skew matrix `L = C M`. Do not modify the result; [`get_isometry_generator_matrix`](@ref) returns a copy.
"""
generator_matrix(b::Bivector) = b.generator
"""Copy of the [`generator_matrix`](@ref)."""
get_isometry_generator_matrix(b::Bivector) = copy(b.generator)
"""Matrix `M C M` of the 2-form `(u, v) ↦ uᵀ M C M v`, exactly skew-symmetric."""
get_2form_matrix(b::Bivector) = skew_part(apply_metric(b.space, b.generator))
"""List of `(i, j, C_ij)` for `i < j`."""
enumerate_indexed(b::Bivector) = [(i, j, b.coefficients[i, j]) for i in 1:dimensions(b) for j in i+1:dimensions(b)]
get_ga_basis_scalar_dictionary(b::Bivector, factor::Real = 1.0) =
    BladeTerms([i, j] => factor * c for (i, j, c) in enumerate_indexed(b) if c != 0.0)

check_same_metric(a, b) = is_same_metric(base_space(a), base_space(b)) ||
    throw(ArgumentError("The objects belong to spaces with different metrics."))

Base.:-(b::Bivector) = new_bivector(b.space, 0.0 .- b.coefficients)
Base.:+(b::Bivector) = b
Base.:+(a::Bivector, b::Bivector) = (check_same_metric(a, b); new_bivector(a.space, a.coefficients + b.coefficients))
Base.:-(a::Bivector, b::Bivector) = (check_same_metric(a, b); new_bivector(a.space, a.coefficients - b.coefficients))
Base.:*(b::Bivector, x::Real) = bivector(b.space, b.coefficients * x)
Base.:*(x::Real, b::Bivector) = b * x
Base.:/(b::Bivector, x::Real) = bivector(b.space, b.coefficients / x)
Base.isapprox(a::Bivector, b::Bivector; kwargs...) = isapprox(a.coefficients, b.coefficients; kwargs...)
Base.show(io::IO, b::Bivector) =
    @printf(io, "%s bivector in %d dimensions with norm_squared = %.6g", nameof(typeof(b.space)), dimensions(b), norm_squared(b))

# ----------------------------------------------------------------------------------------------------- norms

"""
    inner_product(a::Bivector, b::Bivector)

`−½ tr(L_A L_B)`. For blades it is the determinant of the cross Gram matrix times the weights.
"""
function inner_product(a::Bivector, b::Bivector)
    check_same_metric(a, b)
    return negative_half_trace_of_product(a.generator, b.generator)
end
norm_squared(b::Bivector) = inner_product(b, b)
magnitude(b::Bivector) = sqrt(abs(norm_squared(b)))
LinearAlgebra.norm(b::Bivector) = magnitude(b)

"""
    quad_blade_norm_squared(bivector)

`2 |B|⁴ − tr(L⁴)`. It is zero if the bivector is a single blade, and for a Euclidean metric only then.
"""
function quad_blade_norm_squared(b::Bivector)
    l2 = b.generator^2
    return 2.0 * norm_squared(b)^2 - sum(l2 .* l2')
end

"""
    metric_distance_to(a, b)

[`magnitude`](@ref) of the difference of two bivectors.
"""
metric_distance_to(a::Bivector, b::Bivector) = magnitude(a - b)

"""
    euclidean_distance_to(a, b)

Euclidean norm of the difference of the coordinates of two bivectors. Alias: `get_distance_to`.
"""
euclidean_distance_to(a::Bivector, b::Bivector) = norm((a - b).coefficients) * INV_SQRT2
const get_distance_to = euclidean_distance_to

is_non_null(b::Bivector, q::Real) =
    abs(q) > tolerances(b).zero * metric_entry_scale(b.space)^2 * 0.5 * sum(abs2, b.coefficients)

"""
    normalize(bivector)

The bivector divided by its magnitude; a null bivector is returned unchanged.
"""
function LinearAlgebra.normalize(b::Bivector)
    q = norm_squared(b)
    return is_non_null(b, q) ? b / sqrt(abs(q)) : b
end

# ------------------------------------------------------------------------------------- determinant and Pfaffian

"""
    determinant(bivector) -> DeterminantData

Determinant of the coefficient matrix.
"""
determinant(b::Bivector) = from_square_matrix(b.coefficients, tolerances(b).zero)

"""
    pfaffian(bivector) -> DeterminantData

Pfaffian of the coefficient matrix, whose square is the determinant. It is 0 in odd dimensions. `value` gives the number.
"""
function pfaffian(b::Bivector)
    n = dimensions(b)
    m = max_abs(b.coefficients)
    (isodd(n) || m == 0.0) && return DeterminantData(0.0)
    a = copy(b.coefficients)
    result = DeterminantData(1.0)
    # Elimination of two rows and columns at a time, with symmetric pivoting
    for k in 1:2:n-1
        p = k + argmax(abs.(a[k+1:n, k]))
        abs(a[p, k]) > tolerances(b).zero * m || return DeterminantData(0.0)
        if p != k + 1
            a[[k + 1, p], :] = a[[p, k + 1], :]
            a[:, [k + 1, p]] = a[:, [p, k + 1]]
            result = -result
        end
        pivot = a[k, k+1]
        result *= pivot
        r = k+2:n
        a[r, r] += wedge_matrix(a[k, r] / pivot, a[r, k+1])
    end
    return result
end
"""The [`pfaffian`](@ref) as a `Float64`."""
pfaffian_value(b::Bivector) = value(pfaffian(b))

# ------------------------------------------------------------------------------------------------- simplicity

"""
    is_simple_blade(bivector)

True if the bivector is a single blade `u ∧ v`. A fast test of `C³ = −½ ‖C‖² C` on a few fixed vectors.
"""
function is_simple_blade(b::Bivector)
    size_c = norm(b.coefficients)
    size_c == 0.0 && return true
    c = b.coefficients / size_c
    rng = MersenneTwister(0x5EED)
    for _ in 1:min(dimensions(b), 4)
        v = rand(rng, (-1.0, 1.0), dimensions(b))
        u = c * v
        norm(c * (c * u) + 0.5 * u) <= 0.5 * tolerances(b).equivalence * norm(v) || return false
    end
    return true
end

"""
    is_simple_blade_deterministic(bivector, tolerance = tolerances(bivector).zero)

As [`is_simple_blade`](@ref), from the singular values of C.
"""
function is_simple_blade_deterministic(b::Bivector, tolerance::Real = tolerances(b).zero)
    s = singular_values(b.coefficients)
    return length(s) < 3 || s[3] <= tolerance * s[1]
end

# ---------------------------------------------------------------------------------------------- exponential

"""
    exp(bivector) -> Similitude

The isometry `exp(L)` as a product of reflections. See [`exp_as_matrix`](@ref) for the matrix.
"""
Base.exp(b::Bivector) = similitude_from_bivector(b.space, b)

exp_overflow() = throw(OverflowError("The exponential exceeds the range of Float64."))

"""
    exp_as_matrix(bivector)

Matrix of the isometry `exp(L)`.
"""
function exp_as_matrix(b::Bivector)
    r = is_euclidean(b.space) ? exp_matrix_from_skew_planes(canonical_plane_list(b), dimensions(b)) :
        exp_of_isometry_generator(b.space, b.generator)
    all(isfinite, r) || exp_overflow()
    return r
end

"""
    get_cayley_transform_rotor(bivector)

The isometry `(I + L)⁻¹ (I − L)`.
"""
function get_cayley_transform_rotor(b::Bivector)
    a = I + b.generator
    f = lu(a; check = false)
    minimum(abs, diag(f.U)) > 64eps() * dimensions(b) * max(1.0, inf_norm(a)) ||
        throw(GeometryError("The Cayley transform does not exist: the generator has the eigenvalue -1."))
    return f \ (I - b.generator)
end

"""
    apply_exponential(bivector, t, v)

`exp(t L) v`, by Taylor steps for generators of moderate size.
"""
function apply_exponential(b::Bivector, t::Real, vector)
    n = dimensions(b)
    v = check_vector(b.space, vector)
    isfinite(t) || throw(ArgumentError("t must be finite."))
    a = t * b.generator
    size_a = inf_norm(a)
    isfinite(size_a) || throw(OverflowError("t L exceeds the range of Float64."))
    if size_a <= max(1, n ÷ 2)
        steps = max(1, ceil(Int, size_a))
        a ./= steps
        result = v
        for _ in 1:steps
            term, total = result, copy(result)
            for k in 1:30
                term = a * term / k
                total += term
                max_abs(term) <= eps() * max_abs(total) && break
            end
            result = total
        end
    else
        result = general_exp(a) * v
    end
    all(isfinite, result) || exp_overflow()
    return result === v ? copy(v) : result
end
"""`exp(L) v`. See [`apply_exponential`](@ref)."""
apply_exponential_via_taylor(b::Bivector, v) = apply_exponential(b, 1.0, v)

"""
    apply_exponential_via_krylov(bivector, v, t, m)

Approximation of `exp(t L) v` in a Krylov space of at most m dimensions (Arnoldi process). Exact for `m = n`.
"""
function apply_exponential_via_krylov(b::Bivector, vector, t::Real, m::Integer)
    n = dimensions(b)
    v = check_vector(b.space, vector)
    isfinite(t) && all(isfinite, v) || throw(ArgumentError("t and the vector must be finite."))
    m >= 1 || throw(ArgumentError("The Krylov space needs at least one dimension."))
    m = min(m, n)
    beta, size_l = norm(v), norm(b.generator)
    (beta == 0.0 || size_l == 0.0 || t == 0.0) && return copy(v)
    q, h = zeros(n, m + 1), zeros(m + 1, m)
    q[:, 1] = v / beta
    used = m
    for k in 1:m
        w = b.generator * q[:, k]
        for _ in 1:2                       # the second pass removes the rounding errors of the first one
            c = q[:, 1:k]' * w
            h[1:k, k] += c
            w -= q[:, 1:k] * c
        end
        h[k+1, k] = norm(w)
        if h[k+1, k] <= 64eps() * size_l
            used = k
            break
        end
        q[:, k+1] = w / h[k+1, k]
    end
    return q[:, 1:used] * (beta * general_exp(t * h[1:used, 1:used])[:, 1])
end

"""
    apply_exponential_closed_form(bivector, t, v)

`exp(t L) v` from the invariant planes of L. Only for the Euclidean metric.
"""
function apply_exponential_closed_form(b::Bivector, t::Real, v)
    is_euclidean(b.space) || throw(ArgumentError("The closed form needs a Euclidean metric."))
    planes = [(u1, u2, t * w) for (u1, u2, w) in canonical_plane_list(b)]
    return exp_matrix_from_skew_planes(planes, dimensions(b)) * check_vector(b.space, v)
end

# ----------------------------------------------------------------------------------------------- Lie algebra

bracket(s::Space, a::Mat, b::Mat) = 2.0 * skew_part(bivector_isometry_generator_from_coefficients_matrix(s, a) * b)

"""
    commutator(a, b)

The bivector with the generator `L_A L_B − L_B L_A`. Alias: `adjoint_action`.
"""
function commutator(a::Bivector, b::Bivector)
    check_same_metric(a, b)
    return new_bivector(a.space, bracket(a.space, a.coefficients, b.coefficients))
end
const adjoint_action = commutator

"""
    killing_form(a, b)

`(n − 2) tr(L_A L_B)`, the Killing form of the Lie algebra so(p, q).
"""
killing_form(a::Bivector, b::Bivector) = -2.0 * max(dimensions(a) - 2, 0) * inner_product(a, b)

"""
    bch_combinator(a, b)

Baker–Campbell–Hausdorff series up to fourth order for the bivector Z with `exp(Z) ≈ exp(A) exp(B)`.
"""
function bch_combinator(a::Bivector, b::Bivector)
    check_same_metric(a, b)
    x, y = a.coefficients, b.coefficients
    br(p, q) = bracket(a.space, p, q)
    xy = br(x, y)
    xxy = br(x, xy)
    return new_bivector(a.space, x + y + xy / 2.0 + (xxy - br(y, xy)) / 12.0 - br(y, xxy) / 24.0)
end

"""
    slerp(a::Bivector, b::Bivector, t)

Logarithm of the point at t on the geodesic from `exp(A)` to `exp(B)`, or the value of the series
[`bch_combinator`](@ref) if one of the logarithms does not exist or the metric is degenerate.
"""
function slerp(a::Bivector, b::Bivector, t::Real)
    check_same_metric(a, b)
    isfinite(t) || throw(ArgumentError("t must be finite."))
    t <= 0.0 && return a
    t >= 1.0 && return b
    s = a.space
    if !is_degenerate(s)
        try
            r0 = exp_as_matrix(a)
            inverse = metric_matrix_inverse(s) * apply_metric(s, r0)'
            step = exp_of_isometry_generator(s, t * bivector_isometry_generator_matrix_from_rotor_matrix(s, inverse * exp_as_matrix(b)))
            return bivector_from_rotor_matrix(s, r0 * step)
        catch e
            e isa Union{GeometryError,ArgumentError,OverflowError,SingularException} || rethrow()
        end
    end
    return bch_combinator(a, bch_combinator(-a, b) * t)
end

# ------------------------------------------------------------------------------------------------- maps

map_using(b::Bivector, matrix) = (m = check_square(b.space, matrix); new_bivector(b.space, skew_part(m * b.coefficients * m')))
reflect_in_hyperplane(b::Bivector, normal) = map_bivector(similitude(b.space, normal), b)

function reflect_in_subspace(b::Bivector, mirror::Subspace)
    check_same_metric(b, mirror)
    grade(mirror) in (0, dimensions(b)) && return b
    return map_using(b, get_reflection_matrix(mirror))
end

"""`L v`"""
apply_matrix(b::Bivector, v) = b.generator * check_vector(b.space, v)
"""`v ⌋ B = −L v`"""
left_contraction_with_vector(b::Bivector, v) = -apply_matrix(b, v)
"""`B ⌊ v = L v`"""
right_contraction_with_vector(b::Bivector, v) = apply_matrix(b, v)

# The support of B is the range of L.
function support_basis(b::Bivector)
    r = max(dimensions(b) * eps(), tolerances(b).rank)
    return orthonormal_columns(b.generator, r)
end

function project_vector(b::Bivector, vector)
    v = check_vector(b.space, vector)
    q = norm_squared(b)
    is_simple_blade(b) && is_non_null(b, q) && return apply_matrix(b, apply_matrix(b, v)) * (-1.0 / q)
    u = support_basis(b)
    return project_vector(new_blade(b.space, u, 1.0), v)
end

"""`v − project_vector(bivector, v)`"""
rejection_of_vector(b::Bivector, v) = check_vector(b.space, v) - project_vector(b, v)

"""
    solve_support(bivector, y)

The x in the support (the range of L) with `L x = y`, for y in the support.
"""
function solve_support(b::Bivector, vector)
    y = check_vector(b.space, vector)
    q = norm_squared(b)
    is_simple_blade(b) && is_non_null(b, q) && return apply_matrix(b, y) * (-1.0 / q)
    u = support_basis(b)
    size(u, 2) == 0 && return zero(y)
    return u * (pinv(b.generator * u; rtol = max(dimensions(b) * eps(), tolerances(b).rank)) * y)
end
