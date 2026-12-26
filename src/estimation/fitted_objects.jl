# Flats, rounds and subspaces fitted to data points, with derivatives by the points.

# Two parts of the data with a relative difference below this limit are not separated.
const SEPARATION = 1e-10

# The points as the columns of a matrix, and their rates
struct FitData
    x::Matrix{Float64}
    dx::Vector{Matrix{Float64}}
    w::Vector{Float64}
    space::Space
    has_rates::Bool
end
points_of(x::AbstractMatrix) = collect(eachcol(x))
points_of(x) = collect(x)
function FitData(points, weights = nothing)
    list = points_of(points)
    isempty(list) && throw(ArgumentError("expected at least one point"))
    values = [x isa VectorTangent ? x.value : Float64.(x) for x in list]
    allequal(length.(values)) || throw(DimensionMismatch("expected points with the same number of components"))
    x = reduce(hcat, values)
    all(isfinite, x) || throw(ArgumentError("expected finite points"))
    first_tangent = findfirst(p -> p isa VectorTangent, list)
    space = first_tangent === nothing ? euclidean(Base.size(x, 1)) : list[first_tangent].space
    count = first_tangent === nothing ? 0 : direction_count(list[first_tangent])
    metric_matrix(space) == I || throw(ArgumentError("the fits need points of a Euclidean space"))
    dx = [zeros(Base.size(x)) for _ in 1:count]
    for (i, p) in enumerate(list)
        p isa VectorTangent || continue
        direction_count(p) == count || throw(DimensionMismatch("The points have rates for different numbers of directions."))
        foreach(k -> dx[k][:, i] = p.rates[:, k], 1:count)
    end
    w = weights === nothing ? ones(length(list)) : Vector{Float64}(weights)
    length(w) == length(list) && all(>=(0), w) && any(>(0), w) ||
        throw(ArgumentError("expected one weight for each point, at least one of them positive"))
    return FitData(x, dx, w, space, first_tangent !== nothing)
end
vector_result(d::FitData, x, dx) = d.has_rates ? VectorTangent(d.space, x, dx) : x
number_result(d::FitData, x, dx) = d.has_rates ? scalar_from_rates(x, dx) : x
function blade_result(d::FitData, q, n)
    a = subspace(d.space, q, 1.0)
    return d.has_rates ? SubspaceTangent(a, zeros(length(n)), [m * (q' * basis_matrix(a)) for m in n]) : a
end
as_columns(v, n) = reduce(hcat, v; init = zeros(n, 0))

# The k main left singular vectors of a matrix, the sum of the other squared singular values, and the rates of both. The derivative needs only a
# separation of the kept part from the other part. Equal singular values inside one part cause no problem, because the subspace does not depend on
# the choice of their vectors.
function main_directions(a::Matrix{Float64}, da::Vector{Matrix{Float64}}, k::Integer)
    n = Base.size(a, 1)
    0 <= k <= n || throw(ArgumentError("the dimension must be from 0 to $n"))
    f = svd(a; full = true)
    s = [f.S; zeros(n - length(f.S))]
    0 < k < n && s[k] - s[k+1] <= SEPARATION * s[1] &&
        throw(ArgumentError("the kept part and the other part of the data are not separated, so the best subspace is not unique"))
    kept, other = oriented(f.U[:, 1:k]), f.U[:, k+1:n]
    # The rates of A Aᵀ between the two parts, divided by the differences of its eigenvalues
    ak, ao = kept' * a, other' * a
    gaps = [(s[j] - s[i]) * (s[j] + s[i]) for i in k+1:n, j in 1:k]
    rates = [0 < k < n ? other * ((other' * d * ak' + ao * d' * kept) ./ gaps) : zeros(n, k) for d in da]
    return kept, rates, sum(abs2, s[k+1:n]; init = 0.0), Float64[2dot(ao, other' * d) for d in da]
end
# The basis with an orientation that depends only on its span: a large k×k minor of the matrix is positive.
function oriented(q::Matrix{Float64})
    k = Base.size(q, 2)
    k == 0 && return q
    rows, rest = Int[], copy(q)
    for _ in 1:k # the row that is farthest from the span of the rows so far
        sizes = vec(sum(abs2, rest; dims = 2))
        i = findfirst(>((1 - 1e-8) * maximum(sizes)), sizes)
        push!(rows, i)
        e = rest[i, :] / sqrt(sizes[i])
        rest -= (rest * e) * e'
    end
    return det(q[sort(rows), :]) >= 0 ? q : [q[:, 1:k-1] -q[:, k]]
end

"""
    principal_subspace(points, dimension)

The subspace through the origin that is closest to the points, as a named tuple `(subspace, squared_error)`.

The points are the columns of a matrix or a sequence of vectors. If some of them are a [`VectorTangent`](@ref), the results have rates. An error is
raised if the singular values number `dimension` and `dimension + 1` are equal, where the best subspace is not unique.
"""
function principal_subspace(points, dimension::Integer)
    d = FitData(points)
    q, n, error, derror = main_directions(d.x, d.dx, dimension)
    return (subspace = blade_result(d, q, n), squared_error = number_result(d, error, derror))
end

"""
    fit_flat(points, dimension; weights = nothing)

The flat with the smallest sum of squared distances: a line for the dimension 1, a plane for 2.

The result is a named tuple with the `center`, which is the weighted mean of the points, the unit blade `attitude`, and the weighted
`squared_error`. The points are the columns of a matrix or a sequence of vectors. If some of them are a [`VectorTangent`](@ref), the results have
rates, so the function shows how the flat changes when its points move. An error is raised if the points do not decide the direction of the flat.

# Example

```julia
line = fit_flat([0.0 1.0 2.0; 0.1 0.9 2.0; 0.0 0.1 -0.1], 1)
opns_flat(CanonicalCGaGeometricSpace(3), line.center, line.attitude)
```
"""
function fit_flat(points, dimension::Integer; weights = nothing)
    d = FitData(points, weights)
    share, roots = d.w / sum(d.w), sqrt.(d.w)'
    center, dcenter = d.x * share, [x * share for x in d.dx]
    q, n, error, derror = main_directions(roots .* (d.x .- center), [roots .* (x .- c) for (x, c) in zip(d.dx, dcenter)], dimension)
    return (center = vector_result(d, center, as_columns(dcenter, length(center))), attitude = blade_result(d, q, n), squared_error = number_result(d, error, derror))
end

# ----------------------------------------------------------------------------------------------------------------------------- rounds

# The sum of the squared distances ½ Σ w ((ρ − r)² + h²) to a round in the flat c + span Q as a function of c, Q and r. ρ is the distance from c in
# the flat, and h is the distance from the flat. Its rates belong to the steps c + dc, Q + V D and r + dr, where V is a basis of the complement of Q.
# The entries of D are in the order of its columns.
struct Round
    x::Matrix{Float64}
    w::Vector{Float64}
    c::Vector{Float64}
    q::Matrix{Float64}
    r::Float64
    v::Matrix{Float64}
    a::Matrix{Float64}      # coordinates in the flat, k×m
    b::Matrix{Float64}      # coordinates across it
    rho::Vector{Float64}
    u::Matrix{Float64}
end
function Round(x, w, c, q, r)
    n, k = Base.size(q)
    v = (qr(q).Q*eye(n))[:, k+1:n]
    y = x .- c
    a, b = q' * y, v' * y
    rho = norm.(eachcol(a))
    all(>(0), rho) || throw(ArgumentError("a point is at the centre of the round"))
    return Round(x, w, c, q, r, v, a, b, rho, a ./ rho')
end
# The rates of a for the point i: dc, then the matrix D
flat_rates(f::Round, i) = [-f.q' kron(eye(Base.size(f.a, 1)), f.b[:, i]')]
residuals(f::Round) = vec(sqrt.(f.w)' .* [(f.rho .- f.r)'; f.b])
function jacobian_matrix(f::Round)
    n, k = Base.size(f.q)
    blocks = map(eachindex(f.w)) do i
        sqrt(f.w[i]) * [f.u[:, i]'*flat_rates(f, i) -1.0; -f.v' -kron(f.a[:, i]', eye(n - k)) zeros(n - k)]
    end
    return reduce(vcat, blocks)
end
gradient(f::Round) = jacobian_matrix(f)' * residuals(f)
# The second derivatives of ½ Σ w (|y|² − 2 r ρ + r²)
function hessian(f::Round)
    n, k = Base.size(f.q)
    p = n + (n - k) * k
    second, drho = zeros(p, p), zeros(p)
    for i in eachindex(f.w)
        w, rho, u = f.w[i], f.rho[i], f.u[:, i]
        da = flat_rates(f, i)
        g = da' * u
        side = da - u * g'
        second += w / rho * side' * side
        # u·a'' = −2 (V D u)·dc − ρ |D u|²
        mixed = w * kron(u', f.v)
        second[1:n, n+1:p] -= mixed
        second[n+1:p, 1:n] -= mixed'
        second[n+1:p, n+1:p] -= w * rho * kron(u * u', eye(n - k))
        drho += w * g
    end
    total = sum(f.w)
    h = [-f.r*second -drho; -drho' total]
    for j in 1:n
        h[j, j] += total
    end
    return h
end
# The rates of the gradient when the points move and the round stays
function gradient_rates(f::Round, dx)
    n, k = Base.size(f.q)
    p = n + (n - k) * k
    out = zeros(p + 1)
    for i in eachindex(f.w)
        w, u, moved = f.w[i], f.u[:, i], dx[:, i]
        shift = f.q' * moved
        radial = dot(shift, u)
        # The mixed rates of ρ: u·(Dᵀ Vᵀ x') and the parts across u
        second = w / f.rho[i] * (flat_rates(f, i)' * (shift - radial * u))
        second[n+1:p] += w * kron(u, f.v' * moved)
        out[1:p] -= f.r * second
        out[1:n] -= w * moved
        out[p+1] -= w * radial
    end
    return out
end
function moved(f::Round, d)
    n, k = Base.size(f.q)
    # QR of Q + V D keeps the orientation, because its diagonal entries can be made positive.
    q, t = thin_qr(f.q + f.v * reshape(d[n+1:end-1], n - k, k))
    return Round(f.x, f.w, f.c + d[1:n], q .* [t[j, j] < 0 ? -1.0 : 1.0 for j in 1:k]', f.r + d[end])
end

"""
    fit_round(points, dimension = n; weights = nothing)

The round with the smallest sum of squared distances to the points.

`dimension` is the dimension of the flat that contains the round: 2 for a circle, 3 for a sphere. The default is the dimension of the space. The
result is a named tuple `(center, attitude, radius, squared_error, is_converged)`. The points are the columns of a matrix or a sequence of vectors. If
some of them are a [`VectorTangent`](@ref), the results have rates. An error is raised if the points do not decide the round.
"""
function fit_round(points, dimension::Union{Integer,Nothing} = nothing; weights = nothing)
    d = FitData(points, weights)
    n = Base.size(d.x, 1)
    k = something(dimension, n)
    1 <= k <= n || throw(ArgumentError("the dimension must be from 1 to $n"))
    undecided = ArgumentError("the points do not decide the round")
    total = sum(d.w)
    origin = d.x * d.w / total
    unit = sqrt(sum(d.w' .* abs2.(d.x .- origin)) / total)
    unit == 0 && throw(undecided)
    x, roots = (d.x .- origin) / unit, sqrt.(d.w)
    q = main_directions(roots' .* x, Matrix{Float64}[], k)[1]
    # The start is linear: 2 c·a + (r² − c²) = a² for the coordinates a in the flat.
    a = q' * x
    s, rank = minimum_norm_solution(roots .* [2a' ones(length(roots))], roots .* vec(sum(abs2, a; dims = 1)), 1e-10)
    rank == k + 1 || throw(undecided)
    start = Round(x, d.w, q * s[1:k], q, sqrt(max(s[k+1] + sum(abs2, s[1:k]), 0.0)))
    result = least_squares((f, rates) -> (residuals(f), rates ? jacobian_matrix(f) : nothing), moved, start; size = sqrt(total))
    best = result.state
    for _ in 1:2 # Newton steps give the last digits
        h = Symmetric(hessian(best))
        λ = eigvals(h)
        λ[1] > SEPARATION * λ[end] || throw(undecided)
        best = moved(best, -(h \ gradient(best)))
    end
    h = Symmetric(hessian(best))
    rates = [-(h \ gradient_rates(best, dx / unit)) for dx in d.dx]
    # The gradient by the round is zero, so only the points change the error: Σ w ((ρ − r) u·Qᵀx' + b·Vᵀx').
    toward = best.q * ((best.rho .- best.r)' .* best.u) + best.v * best.b
    derror = Float64[2unit * sum(d.w' .* toward .* dx) for dx in d.dx]
    # The rates are for the coordinates with the unit 1/unit, and the origin stays fixed.
    return (center = vector_result(d, origin + unit * best.c, unit * as_columns([s[1:n] for s in rates], n)),
        attitude = blade_result(d, best.q, [best.v * reshape(s[n+1:end-1], n - k, k) for s in rates]),
        radius = number_result(d, unit * best.r, Float64[unit * s[end] for s in rates]),
        squared_error = number_result(d, unit^2 * sum(abs2, residuals(best)), derror), is_converged = result.is_converged)
end
