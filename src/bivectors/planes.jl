# Decomposition of a bivector into commuting blades, B = Σ w_i u_i ∧ v_i.
#
# For a definite metric the planes come from the Schur form of the skew matrix C. For other metrics the planes must be
# invariant under L = C M and commute. S = L² commutes with L and is self-adjoint in the metric, so its eigenspaces are
# M-orthogonal, and each one splits into planes span(v, L v). Two cases have no real commuting planes: complex eigenvalues
# of S, and some nilpotent parts. Then the result contains planes that add up to B but do not commute, and a warning is logged.

const PLANE_TOLERANCE = 1e-9

"""
    canonical_plane_list(bivector) -> Vector{Tuple{Vector, Vector, Float64}}

Triples `(u, v, w)` with `B = Σ w u ∧ v`, where u and v are orthonormal in the Euclidean sense. The blades commute, so the
isometry `exp(B)` is the product of the isometries of the planes. For some bivectors of an indefinite or degenerate metric no
such decomposition exists; then the terms still add up to B, and a warning is logged.
"""
function canonical_plane_list(b::Bivector)
    x = b.planes[]
    x === nothing || return x
    s = b.space
    if is_euclidean(s)
        return b.planes[] = skew_planes(b.coefficients)
    elseif s isa CanonicalQuadraticSpace
        return b.planes[] = commuting_planes(b.coefficients, s.eta)
    end
    c = new_bivector(canonical_space(s), skew_part(map_bivector_to_canonical(s, b.coefficients)))
    planes = SkewPlane[]
    for (u, v, w) in canonical_plane_list(c)
        blade = subspace(s, map_from_canonical(s, [u v]), w)
        push!(planes, (blade.basis[:, 1], blade.basis[:, 2], blade.weight))
    end
    return b.planes[] = planes
end

"""
    decompose_to_blades(bivector)

The commuting blades of [`canonical_plane_list`](@ref) as [`Subspace`](@ref)s. Aliases: `get_invariant_subspaces` and
`get_commuting_subspaces`.
"""
decompose_to_blades(b::Bivector) = [new_blade(b.space, [u v], w) for (u, v, w) in canonical_plane_list(b)]
const get_invariant_subspaces = decompose_to_blades
const get_commuting_subspaces = decompose_to_blades

"""
    get_canonical_subspaces(bivector)

One blade `C_ij e_i ∧ e_j` for each coefficient that is not negligible.
"""
function get_canonical_subspaces(b::Bivector)
    limit = tolerances(b).zero * max_abs(b.coefficients)
    return [basis_subspace(b.space, i, j; weight = c) for (i, j, c) in enumerate_indexed(b) if abs(c) > limit]
end

function commuting_planes(c::Mat, eta::Vec)
    size_c = norm(c)
    size_c == 0.0 && return SkewPlane[]
    length(eta) <= 3 || all(>(0), eta) || all(<(0), eta) || return indefinite_planes(c, eta, size_c)
    return skew_planes(c)
end

function indefinite_planes(c::Mat, eta::Vec, size_c::Real)
    generator = c .* eta'
    planes = nothing
    for method in (planes_from_eigenspaces, planes_from_projectors)
        method === planes_from_eigenspaces && any(iszero, eta) && continue
        planes = method(c, eta, size_c)
        planes === nothing || (planes = orthonormal_planes(planes, size_c))
        planes !== nothing && norm(plane_remainder(c, planes)) <= PLANE_TOLERANCE * size_c &&
            planes_commute(generator, planes, eta) && return planes
    end
    planes = skew_planes(c)
    planes_commute(generator, planes, eta) || accuracy_warning(
        "This bivector has no known decomposition into commuting real blades in this metric. The blades add up to the bivector, " *
        "but the product of their exponentials differs from its exponential.")
    return planes
end

plane_remainder(c::Mat, planes) = foldl((m, p) -> m - p[3] * wedge_matrix(p[1], p[2]), planes; init = c)

# Planes with orthonormal frames, without negligible terms; nothing if a frame is not independent
function orthonormal_planes(planes, size_c::Real)
    result = SkewPlane[]
    for (u, v, w) in planes
        q, r = positive_qr([u v])
        weight = w * r[1, 1] * r[2, 2]
        abs(weight) <= PLANE_TOLERANCE * size_c && abs(w) * norm(u) * norm(v) <= PLANE_TOLERANCE * size_c && continue
        r[1, 1] > 0.0 && r[2, 2] > PLANE_TOLERANCE * norm(v) || return nothing
        push!(result, (q[:, 1], q[:, 2], weight))
    end
    return result
end

# Each plane is invariant under L, and the generators of the planes commute.
function planes_commute(l::Mat, planes, eta::Vec)
    size_l = max(norm(l), TINY)
    generators = Matrix{Float64}[]
    for (u, v, w) in planes
        q = [u v]
        lq = l * q
        norm(lq - q * (q' * lq)) <= 1e-8 * size_l || return false
        push!(generators, w * wedge_matrix(u, v) .* eta')
    end
    for j in eachindex(generators), i in 1:j-1
        ab, ba = generators[i] * generators[j], generators[j] * generators[i]
        norm(ab - ba) <= 1e-8 * size_l^2 && abs(tr(ab)) <= 1e-8 * size_l^2 || return false
    end
    return true
end

# Append the plane of a skew matrix of rank 2, and return true; false if the rank is larger
function add_rank_two_plane!(planes, block::Mat, size_c::Real)
    f = svd(block)
    rank = count(>(PLANE_TOLERANCE * size_c), f.S)
    rank == 0 && return true
    rank == 2 || return false
    p, q = f.U[:, 1], f.U[:, 2]
    push!(planes, (p, q, dot(p, block * q)))
    return true
end

# Vectors of span(W) that are M-orthogonal to span(B)
metric_complement_in(w::Mat, b::Mat, eta::Vec) =
    orthonormal_columns(w * null_space_relative(b' * (eta .* w), 1e-10), 1e-10)

function null_space_relative(a::Mat, tolerance::Real)
    isempty(a) && return eye(size(a, 2))
    f = svd(a; full = true)
    return f.V[:, count(>(tolerance * max(f.S[1], TINY)), f.S)+1:end]
end

# P C Pᵀ with the M-orthogonal projector P on span(B)
function projected_block(c::Mat, b::Mat, eta::Vec)
    mb = eta .* b
    f = lu(b' * mb; check = false)
    issuccess(f) || return nothing
    p = b * (f \ mb')
    return p * c * p'
end

# Eigenspaces of S = L² for a non-degenerate metric
function planes_from_eigenspaces(c::Mat, eta::Vec, size_c::Real)
    n = length(eta)
    l = c .* eta'
    s = l * l
    size_s = opnorm(s)
    planes = SkewPlane[]
    kernel, rest = eye(n), zeros(n, 0)
    if size_s > 0.0
        # Defective zero eigenvalues of S split by about the square root of the rounding error.
        kernel = leading_schur_basis(s, z -> abs(z) <= 1e-7 * size_s)
        kernel === nothing && return nothing
        rest = size(kernel, 2) == 0 ? eye(n) : metric_complement_in(eye(n), kernel, eta)
        size(kernel, 2) + size(rest, 2) == n || return nothing
    end
    if size(rest, 2) > 0
        a = rest' * s * rest
        tol = 1e-8 * size_s
        for (is_real, lo, hi, count) in eigenvalue_groups(eigvals(a), tol)
            is_real || return nothing                       # complex eigenvalues: no real commuting planes
            local_basis = leading_schur_basis(a, z -> abs(imag(z)) <= tol && lo - tol <= real(z) <= hi + tol)
            local_basis !== nothing && size(local_basis, 2) == count || return nothing
            split_eigenspace!(planes, rest * local_basis, c, l, eta, size_c) || return nothing
        end
    end
    if size(kernel, 2) > 0
        block = projected_block(c, kernel, eta)
        block !== nothing && add_rank_two_plane!(planes, block, size_c) || return nothing
    end
    return planes
end

# Groups (is_real, smallest, largest, count) of equal real eigenvalues. Real eigenvalues of S come in pairs, because v and L v
# belong to the same one, so neighbours in the sorted list are paired before the comparison.
function eigenvalue_groups(values, tol::Real)
    groups = Tuple{Bool,Float64,Float64,Int}[]
    any(z -> abs(imag(z)) > tol, values) && return [(false, 0.0, 0.0, length(values))]
    x = sort!(real.(values))
    isodd(length(x)) && return [(false, 0.0, 0.0, length(x))]
    for i in 1:2:length(x)
        lo, hi = x[i], x[i+1]
        if !isempty(groups) && lo - groups[end][3] <= max(tol, 1e-8 * abs(lo))
            _, first_value, _, m = groups[end]
            groups[end] = (true, first_value, hi, m + 2)
        else
            push!(groups, (true, lo, hi, 2))
        end
    end
    return groups
end

function split_eigenspace!(planes, space::Mat, c::Mat, l::Mat, eta::Vec, size_c::Real)
    while size(space, 2) >= 2
        # The vector with the largest |⟨v, v⟩| gives the best conditioned plane span(v, L v).
        g, w = eigh(space' * (eta .* space))
        pick = argmax(abs.(g))
        abs(g[pick]) > 1e-10 || return false
        v = space * w[:, pick]
        plane = orthonormalize_columns([v l*v])
        block = projected_block(c, plane, eta)
        block !== nothing && add_rank_two_plane!(planes, block, size_c) || return false
        space = metric_complement_in(space, plane, eta)
    end
    return size(space, 2) == 0
end

# Spectral projectors of S, which also exist for a degenerate metric
function planes_from_projectors(c::Mat, eta::Vec, size_c::Real)
    n = length(eta)
    l = c .* eta'
    s = l * l
    size_s = max(opnorm(s), TINY)
    planes = SkewPlane[]
    # The rank of the powers of S becomes constant when only the part with eigenvalues ≠ 0 is left.
    power = s / size_s
    rank(m) = count(>(64n * eps()), svdvals(m))
    r = rank(power)
    while true
        next = power * (s / size_s)
        next_rank = rank(next)
        next_rank == r && break
        power, r = next, next_rank
    end
    f = svd(power)
    basis = [f.V[:, r+1:end] f.U[:, 1:r]]
    cond(basis) < 1e12 || return nothing
    inverse = inv(basis)
    null_projector = basis[:, 1:n-r] * inverse[1:n-r, :]
    if r > 0
        values = eigvals((inverse*s*basis)[n-r+1:end, n-r+1:end])
        maximum(abs ∘ imag, values) <= 1e-7 * size_s || return nothing
        means = Float64[]
        for group in eigenvalue_groups(real.(values), PLANE_TOLERANCE * size_s)
            group[1] || return nothing
            push!(means, 0.5 * (group[2] + group[3]))
        end
        for x in means
            p = I - null_projector
            for y in means
                x == y || (p = p * (s - y * I) / (x - y))
            end
            add_rank_two_plane!(planes, p * c * p', size_c) || return nothing
        end
    end
    null_planes = nilpotent_planes(skew_part(null_projector * c * null_projector'), eta, size_c)
    return null_planes === nothing ? nothing : [planes; null_planes]
end

# Planes of the part of C on which L is nilpotent. If L² = 0 there, the range of L is isotropic; each of its vectors h has a
# partner v with h ∧ v in C. The planes that the metric does not see come from the Schur form of the rest.
function nilpotent_planes(c::Mat, eta::Vec, size_c::Real)
    planes = SkewPlane[]
    add_rank_two_plane!(planes, c, size_c) && return planes
    f = svd(c .* eta')
    k = count(>(PLANE_TOLERANCE * size_c), f.S)
    if k > 0
        heads = f.U[:, 1:k]
        u = (heads' * c) .* (eta .^ 2)'          # partners without their radical coordinates
        gram = u * (eta .* u')
        g, q = eigh(0.5 * (gram + gram'))
        any(x -> abs(x) <= PLANE_TOLERANCE * max_abs(g), g) && return nothing
        for j in 1:k
            push!(planes, (heads * q[:, j], u' * q[:, j], 1.0))
        end
    end
    rest = plane_remainder(c, planes)
    norm(rest .* eta') <= PLANE_TOLERANCE * size_c || return nothing
    return [planes; skew_planes(rest)]
end

# --------------------------------------------------------------------------- exponential of one weighted plane

# Normals (n1, n2) with H(n1) H(n2) = exp(w (u vᵀ − v uᵀ) M), or the matrix of the exponential if the metric is almost null on the
# plane, where the normals would be inaccurate.
#
# In an M-orthogonal basis p, q of the plane with ⟨p, p⟩ = λ, the generator maps p to a multiple of q. The two normals are p turned
# by plus and minus a quarter of the total angle.
function plane_exponential(s::Space, u::Vec, v::Vec, w::Real)
    g11, g12, g22 = inner_product(s, u, u), inner_product(s, u, v), inner_product(s, v, v)
    d = determinant_2x2_symmetric(g11, g22, g12)
    mean, radius = 0.5 * (g11 + g22), hypot(0.5 * (g11 - g22), g12)
    lambda = mean >= 0.0 ? mean + radius : mean - radius
    angle = w * sqrt(abs(d))
    if abs(lambda) > metric_entry_scale(s) * (dot(u, u) + dot(v, v)) / 32.0
        theta = 0.5 * atan(2.0 * g12, g11 - g22) + (mean >= 0.0 ? 0.0 : pi / 2)
        sn, cs = sincos(theta)
        p, q = cs * u + sn * v, cs * v - sn * u
        root = sqrt(abs(lambda))
        c, sc = d > 0.0 ? (cos(0.25 * angle), unnormalized_sinc(0.25 * angle)) : (cosh(0.25 * angle), sinhc(0.25 * angle))
        kappa = 0.25 * copysign(w * root * sc, w * lambda)
        normals = [(c/root)*p-kappa*q (c/root)*p+kappa*q]
        all(isfinite, normals) || exp_overflow()
        return normals, nothing
    end
    f1, half = d > 0.0 ? (unnormalized_sinc(angle), unnormalized_sinc(0.5 * angle)) : (sinhc(angle), sinhc(0.5 * angle))
    l = bivector_isometry_generator_from_coefficients_matrix(s, w * wedge_matrix(u, v))
    r = I + f1 * l + 0.5 * half^2 * l^2
    all(isfinite, r) || exp_overflow()
    return nothing, r
end
