# Canonical decomposition of an orthogonal matrix, and the logarithms of isometries that build on it.
#
# Every orthogonal matrix is a product of commuting rotations in orthogonal planes and at most one reflection. A
# general eigen-solver is not suitable for finding them: for repeated eigenvalues it can return dependent vectors, and it
# does not say how the eigenvalues -1 pair up into half turns. Only orthogonal transformations are used here. The
# eigenvalues cos θ of the symmetric part split the space into three invariant subspaces. Near θ = 0 and θ = π the planes
# come from the skew part, whose values sin θ are well-conditioned there. Between them, a plane is spanned by an
# eigenvector x of the symmetric part and Q·x, and is then deflated.

"""
    RotationPlane

A rotation that takes the unit vector `u` towards the orthogonal unit vector `v` by an angle in (0, π].
"""
struct RotationPlane
    u::Vector{Float64}
    v::Vector{Float64}
    cos::Float64
    sin::Float64
end

"""Angle of the rotation, in (0, π]."""
plane_angle(p::RotationPlane) = atan(p.sin, p.cos)

"""True if the rotation is a half turn."""
is_half_turn(p::RotationPlane) = p.cos < 0.0 && p.sin == 0.0

"""True if `AᵀA` equals the identity to the absolute tolerance."""
is_near_orthogonal(a::Mat, tolerance::Real = 1e-10) =
    size(a, 1) == size(a, 2) && max_abs(a' * a - I) <= tolerance

"""
    OrthogonalMatrixDecomposition(q)

The planes and the optional reflection normal of a real orthogonal matrix:
fields `dimensions`, `planes` (a vector of [`RotationPlane`](@ref)) and `reflection_normal` (a vector or `nothing`).
"""
struct OrthogonalMatrixDecomposition
    dimensions::Int
    planes::Vector{RotationPlane}
    reflection_normal::Union{Nothing,Vector{Float64}}
end

function OrthogonalMatrixDecomposition(matrix::Mat)
    a = Matrix{Float64}(matrix)
    n = LinearAlgebra.checksquare(a)
    planes = RotationPlane[]
    n == 0 && return OrthogonalMatrixDecomposition(0, planes, nothing)
    cosines, vectors = eigh(0.5 * (a + a'))
    upper = splitting_threshold(cosines, 0.2, 0.8)
    lower = splitting_threshold(cosines, -0.8, -0.2)
    add_outer_planes!(planes, a, vectors[:, cosines .>= upper])
    add_middle_planes!(planes, a, vectors[:, lower .<= cosines .< upper])
    normal = add_outer_planes!(planes, a, vectors[:, cosines .< lower])
    return OrthogonalMatrixDecomposition(n, planes, normal)
end

# Middle of the widest gap of the cosines in (lo, hi). It never separates the two equal cosines of one plane.
function splitting_threshold(cosines::Vec, lo::Real, hi::Real)
    points = [lo; sort(filter(c -> lo < c < hi, cosines)); hi]
    k = argmax(diff(points))
    return 0.5 * (points[k] + points[k+1])
end

# Orthonormal pairs (u, v) with A u = σ v and A v = −σ u for the skew part A, and the remaining kernel vector for an odd
# size. The Hessenberg form of a skew matrix is tridiagonal. It maps the even coordinates to the odd ones by a
# bidiagonal matrix, whose singular vectors span the invariant planes.
function skew_canonical_planes(matrix::Mat)
    n = size(matrix, 1)
    a = 0.5 * (matrix - matrix')
    if n > 2
        f = hessenberg(a)
        t, q = Matrix(f.H), Matrix(f.Q)
    else
        t, q = a, eye(n)
    end
    first_count, second_count = (n + 1) ÷ 2, n ÷ 2
    planes = Tuple{Vector{Float64},Vector{Float64}}[]
    second_count == 0 && return planes, q[:, 1]
    b = zeros(second_count, first_count)
    for j in 1:second_count
        b[j, j] = 0.5 * (t[2j, 2j-1] - t[2j-1, 2j])
        j < first_count && (b[j, j+1] = 0.5 * (t[2j, 2j+1] - t[2j+1, 2j]))
    end
    f = svd(b; full = true)
    q1, q2 = q[:, 1:2:end], q[:, 2:2:end]
    for k in 1:second_count
        push!(planes, (q1 * f.Vt[k, :], q2 * f.U[:, k]))
    end
    return planes, first_count > second_count ? q1 * f.Vt[end, :] : nothing
end

# Add the rotation in span(u, v), with its angle taken from the matrix itself.
function add_rotation_plane!(planes, a::Mat, u::Vector{Float64}, v::Vector{Float64})
    ru, rv = a * u, a * v
    c = 0.5 * (dot(u, ru) + dot(v, rv))
    s = 0.5 * (dot(v, ru) - dot(u, rv))
    len = hypot(c, s)
    c, s = c / len, s / len
    # Angles at the level of the rounding error are not distinguishable from 0 or π.
    if abs(s) <= 0.5e-16 * size(a, 1)
        c > 0.0 && return
        c, s = -1.0, 0.0
    end
    push!(planes, s >= 0.0 ? RotationPlane(u, v, c, s) : RotationPlane(v, u, c, -s))
    return
end

function add_outer_planes!(planes, a::Mat, basis::Mat)
    size(basis, 2) == 0 && return nothing
    pairs, kernel = skew_canonical_planes(basis' * (a * basis))
    for (u, v) in pairs
        add_rotation_plane!(planes, a, basis * u, basis * v)
    end
    return kernel === nothing ? nothing : basis * kernel
end

function add_middle_planes!(planes, a::Mat, basis::Mat)
    while size(basis, 2) >= 2
        r = basis' * (a * basis)
        u = eigh(0.5 * (r + r'))[2][:, 1]
        v = r * u
        for _ in 1:2
            v = normalize(v - dot(v, u) * u)
        end
        add_rotation_plane!(planes, a, basis * u, basis * v)
        size(basis, 2) == 2 && return
        q = qr([u v]).Q * eye(size(basis, 2))
        basis = basis * q[:, 3:end]
    end
end

"""
    Matrix(d::OrthogonalMatrixDecomposition)

The orthogonal matrix rebuilt from the planes and the reflection normal.
"""
function Base.Matrix(d::OrthogonalMatrixDecomposition)
    m = eye(d.dimensions)
    for p in d.planes
        m += (p.cos - 1.0) * (p.u * p.u' + p.v * p.v') + p.sin * (p.v * p.u' - p.u * p.v')
    end
    d.reflection_normal === nothing || (m -= 2.0 * d.reflection_normal * d.reflection_normal')
    return m
end

no_real_logarithm() = throw(ArgumentError("An orthogonal matrix with determinant -1 has no real logarithm."))

"""
    get_logarithm(d::OrthogonalMatrixDecomposition)

`Σ θ (v uᵀ − u vᵀ)`. A reflection has no real logarithm.
"""
function get_logarithm(d::OrthogonalMatrixDecomposition)
    d.reflection_normal === nothing || no_real_logarithm()
    m = zeros(d.dimensions, d.dimensions)
    for p in d.planes
        m += plane_angle(p) * wedge_matrix(p.v, p.u)
    end
    return m
end

# ------------------------------------------------------------------------------- logarithms of isometries

const SMALL_ISOMETRY_LIMIT = 0.0625
# Coefficients of the series asinh(x) = x (1 + a₁ x² + a₂ x⁴ + …)
const ASINH_COEFFICIENTS = accumulate((a, m) -> -a * (2m - 1)^2 / (2.0m * (2m + 1)), 1:6; init = 1.0)

"""
    log_of_small_isometry(skew_part, isometry)

`log(M)` of an isometry close to the identity, or `nothing` if it is not close.

The metric-skew part `S = (M − M⁻¹)/2` equals `sinh(L)`, so `L = asinh(S)`. The error of a logarithm of M is relative to
the norm of M; the error of this series is relative to the norm of L.
"""
function log_of_small_isometry(s::Mat, isometry::Mat)
    norm(s) <= SMALL_ISOMETRY_LIMIT || return nothing
    # sinh(L) is also small for angles near π, so the symmetric part must be close to the identity too.
    norm(isometry - s - I) <= SMALL_ISOMETRY_LIMIT || return nothing
    square = s * s
    correction = zeros(size(s))
    for a in reverse(ASINH_COEFFICIENTS)
        correction = square * (correction + a * I)
    end
    return s + s * correction
end

"""
    log_of_plane_isometry(skew_part, isometry)

`log(M)` of an isometry of a 2D or 3D space with determinant 1, or `nothing` in all other cases.

Such an isometry moves only the vectors of one plane, so `S = (M − M⁻¹)/2` is a multiple of the logarithm, and the factor is
a smooth function of half the trace of the map in the plane. The eigenvalues of a boost differ by `e^{2λ}`, which is the error
factor of a logarithm computed from them; S avoids it.
"""
function log_of_plane_isometry(s::Mat, isometry::Mat)
    n = size(isometry, 1)
    n in (2, 3) && all(isfinite, s) || return nothing
    c = 0.5 * (tr(isometry) - (n - 2))
    # S does not define the plane near c = -1 (a half turn). Below -1 there is no real logarithm.
    c > -0.9 && det(isometry) > 0.0 || return nothing
    if c > 2.0
        factor = acosh(c) / sqrt((c - 1.0) * (c + 1.0))
    else
        t2 = (c - 1.0) / (c + 1.0)
        t = sqrt(abs(t2))
        ratio = t == 0.0 ? 1.0 : (t2 > 0.0 ? atanh(t) : atan(t)) / t
        factor = 2.0 * ratio / (c + 1.0)
    end
    return s * factor
end

"""
    log_of_orthogonal(r)

Principal logarithm of a rotation matrix, exactly skew-symmetric. Raises `ArgumentError` for determinant -1.
"""
function log_of_orthogonal(r::Mat)
    n = LinearAlgebra.checksquare(r)
    if n < 2
        n == 1 && r[1, 1] < 0.0 && no_real_logarithm()
        return zeros(n, n)
    end
    det(r) < 0.0 && no_real_logarithm()
    l = log_of_small_isometry(0.5 * (r - r'), r)
    l === nothing && (l = get_logarithm(OrthogonalMatrixDecomposition(r)))
    return skew_part(l)
end
