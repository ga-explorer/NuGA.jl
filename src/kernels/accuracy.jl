# Application of products of reflections with error-free transformations.
#
# A versor is stored as unit normals (n × k), co-normals M·n (n × k) and squared norms ⟨n, n⟩ (k). The reflection
# is H(n) x = x − 2 ⟨x, n⟩ n / ⟨n, n⟩, and in the product H(n₁) H(n₂) … H(n_k) the last normal acts first.

"""
    apply_versor(x, normals, conormals, norms_sq, scale) -> Vector

`scale · H(n₁) … H(n_k) x`. The rounding error of each step is added back in the next one.
"""
function apply_versor(x::Vec, normals::Mat, conormals::Mat, norms_sq::Vec, scale::Real)
    y = map_columns(reshape(x, :, 1), normals, conormals, norms_sq, scale)
    return vec(y)
end

"""
    map_columns(m, normals, conormals, norms_sq, scale) -> Matrix

[`apply_versor`](@ref) for every column of `m`.
"""
function map_columns(m::Mat, normals::Mat, conormals::Mat, norms_sq::Vec, scale::Real)
    x = Matrix{Float64}(m)
    n, k = size(normals)
    err = zeros(n)
    @inbounds for j in axes(x, 2)
        fill!(err, 0.0)
        for r in k:-1:1
            s = c = 0.0
            for i in 1:n
                xi = x[i, j] + err[i]
                x[i, j] = xi
                p = xi * conormals[i, r]
                s, c = accumulate_compensated(s, c, p, fma(xi, conormals[i, r], -p))
            end
            d = s + c
            if d == 0.0
                fill!(err, 0.0)
                continue
            end
            tau = -2.0 * d / norms_sq[r]
            for i in 1:n
                p, pe = two_product(tau, normals[i, r])
                x[i, j], se = two_sum(x[i, j], p)
                err[i] = pe + se
            end
        end
        for i in 1:n
            x[i, j] = (x[i, j] + err[i]) * scale
        end
    end
    return x
end

"""
    map_bivector_matrix(b, normals, conormals, norms_sq, scale) -> Matrix

`scale² · V B Vᵀ` for the product V of reflections, with one rank-2 update for each reflection.
The result is exactly skew-symmetric.
"""
function map_bivector_matrix(b::Mat, normals::Mat, conormals::Mat, norms_sq::Vec, scale::Real)
    b = skew_part(b)
    n = size(b, 1)
    for r in length(norms_sq):-1:1
        nr = view(normals, :, r)
        p = b * view(conormals, :, r)
        any(!iszero, p) || continue
        c = -2.0 / norms_sq[r]
        @inbounds for j in 1:n, i in 1:j-1
            b[i, j] += c * (p[i] * nr[j] - p[j] * nr[i])
            b[j, i] = -b[i, j]
        end
    end
    s2 = scale * scale
    return s2 == 1.0 ? b : b * s2
end

"""
    scale_normals(normals) -> unit

Scale each column by a power of two, which is exact, so that its largest entry is in `[1, 2)`.
"""
function scale_normals(normals::Mat)
    unit = Matrix{Float64}(normals)
    for r in axes(unit, 2)
        m = max_abs(view(unit, :, r))
        isfinite(m) || throw(GeometryError("Normal vector $r contains NaN or infinity."))
        m > 0.0 || throw(GeometryError("Normal vector $r is zero. Reflections along zero vectors are undefined."))
        @views unit[:, r] .= ldexp.(unit[:, r], -exponent(m))
    end
    return unit
end
