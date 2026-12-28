# Oriented curves, surfaces and solids as domains of integration.

"""
    IntegralEstimate

An integral with an estimate of its error. The fields are `value`, `error`, `evaluations`, the number of points at which the function was evaluated,
and `converged`, whether the error is within the tolerance. The error compares every piece with its parts, so it is usually much larger than the real
error.
"""
struct IntegralEstimate{T}
    value::T
    error::Float64
    evaluations::Int
    converged::Bool
end

# One oriented piece. `each_point(action, cell, order)` calls the action with the position, the oriented blade of the tangent vectors, and the weight
# at every node.
abstract type IntegrationCell end

# The image of a box [0, 1]^m or of the simplex uᵢ ≥ 0, Σ uᵢ ≤ 1. The coordinates of the parametrization are base + basis·u.
struct MappedCell <: IntegrationCell
    algebra::GeometricAlgebra
    map::Any
    base::Vector{Float64}
    basis::Matrix{Float64}
    sign::Float64
    is_simplex::Bool
    periodic::Vector{Bool}
end
cell_dimension(c::MappedCell) = size(c.basis, 2)
with_sign(c::MappedCell, s) = MappedCell(c.algebra, c.map, c.base, c.basis, s, c.is_simplex, c.periodic)

const Order = Union{Integer,Tuple{Vararg{Integer}},AbstractVector{<:Integer}}

function cell_rule(c::MappedCell, order::Order)
    m = cell_dimension(c)
    counts = order isa Integer ? fill(order, m) : order
    length(counts) == m || throw(DimensionMismatch("Expected one order for each of the $m coordinates."))
    c.is_simplex && return simplex_rule(m, maximum(counts))
    return product_rule([p ? periodic_rule(4n) : gauss_legendre_rule(n) for (n, p) in zip(counts, c.periodic)])
end
function each_point(action, c::MappedCell, order::Order)
    m = cell_dimension(c)
    if m == 0
        action(vector_value(c.map(c.base...)), scalar(c.algebra, c.sign), 1.0)
        return
    end
    rule, t = cell_rule(c, order), direction_truncation(m)
    for (u, w) in zip(eachcol(c.base .+ c.basis * rule.nodes), rule.weights)
        x = c.map((ScalarJet(t, [u[i]; c.basis[i, :]]) for i in eachindex(u))...)
        blade = scalar(c.algebra, c.sign)
        for i in 1:m
            blade = op(blade, derivative_of(x, i))
        end
        action(vector_value(x), blade, w)
    end
end
function faces(c::MappedCell)
    m = cell_dimension(c)
    out = MappedCell[]
    add(base, basis, sign, periodic) = push!(out, MappedCell(c.algebra, c.map, base, basis, sign, c.is_simplex && m > 2, periodic))
    if c.is_simplex
        corners = [c.base c.base .+ c.basis]
        for i in 1:m+1
            rest = corners[:, 1:m+1 .!= i]
            add(rest[:, 1], rest[:, 2:end] .- rest[:, 1], c.sign * (-1.0)^(i - 1), fill(false, m - 1))
        end
        return out
    end
    for i in 1:m
        c.periodic[i] && continue  # the two faces are the same and have opposite signs
        others = 1:m .!= i
        s = c.sign * (-1.0)^(i - 1)
        add(c.base + c.basis[:, i], c.basis[:, others], s, c.periodic[others])
        add(c.base, c.basis[:, others], -s, c.periodic[others])
    end
    return out
end
function split_cell(c::MappedCell)
    m = cell_dimension(c)
    piece(base, basis) = MappedCell(c.algebra, c.map, base, basis, c.sign, c.is_simplex, fill(false, m))
    c.is_simplex && return [piece(p[:, 1], p[:, 2:end] .- p[:, 1]) for p in halves([c.base c.base .+ c.basis])]
    half = 0.5c.basis
    return [piece(c.base + half * collect(Float64, reverse(i)), half) for i in vec(collect(Iterators.product(ntuple(_ -> 0:1, m)...)))]
end

# A flat simplex with the given corners, one in each column
struct SimplexCell <: IntegrationCell
    algebra::GeometricAlgebra
    corners::Matrix{Float64}
    sign::Float64
    blade::Multivector
end
function SimplexCell(ga::GeometricAlgebra, corners::Matrix{Float64}, sign::Float64)
    blade = scalar(ga, sign)
    for i in 2:size(corners, 2)
        blade = op(blade, vector(ga, corners[:, i] - corners[:, 1]))
    end
    return SimplexCell(ga, corners, sign, blade)
end
cell_dimension(c::SimplexCell) = size(c.corners, 2) - 1
with_sign(c::SimplexCell, s) = SimplexCell(c.algebra, c.corners, s)
function each_point(action, c::SimplexCell, order::Order)
    m = cell_dimension(c)
    if m == 0
        action(vector(c.algebra, c.corners[:, 1]), c.blade, 1.0)
        return
    end
    rule = simplex_rule(m, maximum(order))
    for (x, w) in zip(eachcol(c.corners[:, 1] .+ (c.corners[:, 2:end] .- c.corners[:, 1]) * rule.nodes), rule.weights)
        action(vector(c.algebra, x), c.blade, w)
    end
end
faces(c::SimplexCell) = (n = size(c.corners, 2); [SimplexCell(c.algebra, c.corners[:, 1:n .!= i], c.sign * (-1.0)^(i - 1)) for i in 1:n])
split_cell(c::SimplexCell) = [SimplexCell(c.algebra, p, c.sign) for p in halves(c.corners)]

# The two parts of a simplex that is cut in the middle of its longest edge
function halves(corners::Matrix{Float64})
    n = size(corners, 2)
    _, i, j = maximum((sum(abs2, corners[:, i] - corners[:, j]), -i, -j) for i in 1:n for j in i+1:n)
    a, b = copy(corners), copy(corners)
    a[:, -j] = b[:, -i] = 0.5 * (corners[:, -i] + corners[:, -j])
    return [a, b]
end
function vector_value(x)
    x isa AnyMultivector && is_k_vector(value(x), 1) || throw(ArgumentError("The points of a domain are vectors."))
    return value(x)
end
integral_size(x::Multivector) = enorm(x)
integral_size(x) = norm(x)

"""
    IntegrationDomain

A sum of oriented pieces of the same dimension: points, curves, surfaces or solids in the vectors of an algebra.

Create one with [`parametrized_domain`](@ref), [`curve_domain`](@ref), [`simplex_domain`](@ref), [`polyline_domain`](@ref), [`box_domain`](@ref) or
[`mesh_domain`](@ref). The domains can be added, subtracted and reversed with `+` and `-`. A minus sign reverses the orientation. The order of the
parameters of a piece gives its orientation, and [`boundary`](@ref) has the orientation of Stokes' theorem.

In the functions for domains, `order` is the number of Gauss nodes for every coordinate, or a vector with a number for each of them. A periodic
coordinate gets four times as many nodes at equal distances.
"""
struct IntegrationDomain
    cells::Vector{IntegrationCell}
    function IntegrationDomain(cells)
        isempty(cells) && throw(ArgumentError("A domain needs at least one piece."))
        allequal(cell_dimension(c) for c in cells) && all(c -> c.algebra == cells[1].algebra, cells) ||
            throw(ArgumentError("The pieces of a domain have the same dimension and the same algebra."))
        return new(cells)
    end
end

"""
    parametrized_domain(f, bounds; periodic = false, simplex = false)

The points `f(u₁, …, uₘ)` for coordinates between the given bounds, such as `[(0, 1), (0, 2π)]`. f returns a vector of a geometric algebra.

`periodic` says which coordinates close on themselves, as an angle does. They have no boundary. `simplex = true` keeps only the points with
`Σ (uᵢ - aᵢ)/(bᵢ - aᵢ) ≤ 1`.
"""
function parametrized_domain(f, bounds; periodic = false, simplex::Bool = false)
    a, b = Float64[first(p) for p in bounds], Float64[last(p) for p in bounds]
    m = length(a)
    flags = periodic isa Bool ? fill(periodic, m) : collect(Bool, periodic)
    m > 0 && length(flags) == m && all(isfinite, a) && all(isfinite, b) ||
        throw(ArgumentError("Expected two finite bounds for each coordinate, and one periodic flag for each."))
    simplex && any(flags) && throw(ArgumentError("A simplex has no periodic coordinates."))
    return IntegrationDomain([MappedCell(algebra(vector_value(f(a...))), f, a, diagm(b - a), 1.0, simplex, flags)])
end
"""
    curve_domain(f, start, stop; periodic = false)

The curve `f(t)` from start to stop.
"""
curve_domain(f, start::Real, stop::Real; periodic::Bool = false) = parametrized_domain(f, [(start, stop)]; periodic)
"""
    mesh_domain(ga, points, simplices)

A mesh of segments, triangles or tetrahedra. Each column of `points` has the coordinates of one point, and `simplices` is a list with the numbers of
the corners of each element, counted from 1. The order of the corners gives the orientation.
"""
function mesh_domain(ga, points::AbstractMatrix{<:Real}, simplices)
    all(isfinite, points) || throw(ArgumentError("The coordinates of the points must be finite."))
    ga, x = as_algebra(ga), Matrix{Float64}(points)
    return IntegrationDomain(map(collect(simplices)) do s
        k = collect(Int, s)
        !isempty(k) && allunique(k) && all(i -> 1 <= i <= size(x, 2), k) || throw(ArgumentError("$k is not a list of different numbers of points."))
        SimplexCell(ga, x[:, k], 1.0)
    end)
end
"""
    simplex_domain(points)

The point, segment, triangle, tetrahedron … with the given corners, in this order.
"""
simplex_domain(points::AbstractVector{Multivector}) = mesh_domain(algebra(points[1]), coordinates(points), [eachindex(points)])
"""
    polyline_domain(points; closed = false)

The segments from each point to the next one.
"""
function polyline_domain(points::AbstractVector{Multivector}; closed::Bool = false)
    n = length(points)
    n >= 2 || throw(ArgumentError("A polyline needs at least two points."))
    return mesh_domain(algebra(points[1]), coordinates(points), [(i, mod1(i + 1, n)) for i in 1:(closed ? n : n - 1)])
end
"""
    box_domain(corner, edges)

The parallelepiped with the given corner and edges, such as a rectangle or a brick.
"""
box_domain(corner::Multivector, edges::AbstractVector{Multivector}) =
    parametrized_domain((u...) -> foldl(+, (c * e for (c, e) in zip(u, edges)); init = corner), fill((0.0, 1.0), length(edges)))

function coordinates(points)
    d = dimension(algebra(points[1]))
    n = d === nothing ? maximum(span_dimension, points) : d
    return reduce(hcat, (to_vector(vector_value(p), n) for p in points))
end

algebra(d::IntegrationDomain) = d.cells[1].algebra
"""The dimension of a domain: 0 for points, 1 for curves, 2 for surfaces and 3 for solids."""
dimension(d::IntegrationDomain) = cell_dimension(d.cells[1])
Base.length(d::IntegrationDomain) = length(d.cells)
Base.:+(a::IntegrationDomain, b::IntegrationDomain) = IntegrationDomain([a.cells; b.cells])
Base.:-(d::IntegrationDomain) = IntegrationDomain([with_sign(c, -c.sign) for c in d.cells])
Base.:-(a::IntegrationDomain, b::IntegrationDomain) = a + (-b)
Base.show(io::IO, d::IntegrationDomain) = print(io, "IntegrationDomain(dimension = ", dimension(d), ", pieces = ", length(d), ")")

"""
    boundary(domain)

The oriented boundary, or `nothing` if the domain has none. Elements of a mesh lose the faces that they share.
"""
function boundary(d::IntegrationDomain)
    dimension(d) == 0 && return nothing
    out, shared, keys = IntegrationCell[], Dict{Vector{Vector{Float64}},Tuple{Int,SimplexCell,Int}}(), Vector{Vector{Float64}}[]
    for cell in d.cells, face in faces(cell)
        if face isa SimplexCell
            # Faces with the same corners in space are the same, also if they come from different meshes.
            corners = [collect(c) for c in eachcol(face.corners .+ 0.0)]
            order = sortperm(corners)
            parity = iseven(count(order[i] > order[j] for i in eachindex(order) for j in i+1:length(order))) ? 1 : -1
            key = corners[order]
            haskey(shared, key) || push!(keys, key)
            n, first_face, first_parity = get(shared, key, (0, face, parity))
            shared[key] = (n + Int(face.sign) * parity, first_face, first_parity)
        else
            push!(out, face)
        end
    end
    for key in keys
        n, face, parity = shared[key]
        append!(out, fill(with_sign(face, float(sign(n) * parity)), abs(n)))
    end
    return isempty(out) ? nothing : IntegrationDomain(out)
end
"""
    cone(domain, apex)

All segments from a point to a domain. The cone of a closed surface with outward orientation is the solid inside: parts that the segments cover twice
have opposite signs, so the apex can be anywhere. For a domain D of dimension m > 0 the boundary of the cone is D minus the cone of the boundary of D.
"""
function cone(d::IntegrationDomain, apex::Multivector)
    p = to_vector(apex, d.cells[1] isa SimplexCell ? size(d.cells[1].corners, 1) : nothing)
    return IntegrationDomain(map(d.cells) do c
        c isa SimplexCell && return SimplexCell(c.algebra, [p c.corners], c.sign)
        c.is_simplex && throw(ArgumentError("The cone of a curved simplex is not available; use a box of parameters."))
        n, m = size(c.basis)
        f = c.map
        MappedCell(c.algebra, (t, u...) -> apex + t * (f(u...) - apex), [0.0; c.base], [1.0 zeros(1, m); zeros(n) c.basis], c.sign, false,
            [false; c.periodic])
    end)
end

# --------------------------------------------------------------------------------------------------------- integrals

function cell_integral(f, c::IntegrationCell, order)
    total, count = nothing, 0
    each_point(c, order) do x, blade, w
        v = f(x, blade) * w
        total = total === nothing ? v : total + v
        count += 1
    end
    return total, count
end
undirected(f) = (x, blade) -> f(x) * norm(blade)

"""
    integrate(f, domain; order = 8)

`∫ f(x) |dX|`, the integral of a field with the length, area or volume. f returns a number, a multivector or an array.

The size of a piece is always positive, so the orientation does not matter. For the boundary points of a curve, use [`integrate_directed`](@ref).
"""
integrate(f, d::IntegrationDomain; order::Order = 8) = integrate_directed(undirected(f), d; order)
"""
    integrate_directed(f, domain; order = 8)

`∫ f(x, dX)` of a function that is linear in the directed measure dX, a blade of the tangent space.

Examples are `(x, dx) -> sp(F(x), dx)` for the work of a force and `(x, dS) -> dS * F(x)`. The fundamental theorem says that the integral of
`f(x, dS)` over the boundary is the integral of `Σᵢ ∂ᵢ f(x, eⁱ ⌋ dX)` over the domain, where the derivative ∂ᵢ does not act on dX. For points,
dX is the sign of the point.
"""
integrate_directed(f, d::IntegrationDomain; order::Order = 8) = foldl(+, (cell_integral(f, c, order)[1] for c in d.cells))
"""
    integrate_adaptive(f, domain; relative_tolerance = 1e-10, absolute_tolerance = 1e-14, order = 8, max_evaluations = 200_000)

As [`integrate`](@ref), with pieces that are cut until the estimated error is within the tolerance. Use it for functions that change fast in a small
region or that are not smooth. The result is an [`IntegralEstimate`](@ref).
"""
integrate_adaptive(f, d::IntegrationDomain; options...) = integrate_directed_adaptive(undirected(f), d; options...)
"""
    integrate_directed_adaptive(f, domain; …)

As [`integrate_directed`](@ref), with the options of [`integrate_adaptive`](@ref).
"""
function integrate_directed_adaptive(f, d::IntegrationDomain; relative_tolerance::Real = 1e-10, absolute_tolerance::Real = 1e-14, order::Order = 8,
    max_evaluations::Integer = 200_000)
    dimension(d) == 0 && return IntegralEstimate(integrate_directed(f, d; order), 0.0, length(d), true)
    evaluations = 0
    function evaluated(c)
        v, n = cell_integral(f, c, order)
        evaluations += n
        return c, v
    end
    function refine((cell, v))
        children = map(evaluated, split_cell(cell))
        total = sum(last, children)
        error = integral_size(total - v)
        isfinite(error) || throw(ArgumentError("The function has values that are not finite."))
        return (; error, total, children)
    end
    groups = [refine(evaluated(c)) for c in d.cells]
    while true
        value, error = sum(g.total for g in groups), sum(g.error for g in groups)
        converged = error <= max(absolute_tolerance, relative_tolerance * integral_size(value))
        (converged || evaluations >= max_evaluations) && return IntegralEstimate(value, error, evaluations, converged)
        # Cut all pieces with an error near the largest one, so that the sum above is not computed for each of them.
        sort!(groups; by = g -> g.error, rev = true)
        limit, cut = 0.25 * groups[1].error, 0
        added = eltype(groups)[]
        while cut < length(groups) && groups[cut+1].error >= limit && evaluations < max_evaluations
            cut += 1
            append!(added, map(refine, groups[cut].children))
        end
        groups = [groups[cut+1:end]; added]
    end
end

# ------------------------------------------------------------------------------------------------- sizes and moments

"""
    measure(domain; order = 8)

The length, area or volume. For points it is their number.
"""
measure(d::IntegrationDomain; order::Order = 8) = integrate(_ -> 1.0, d; order)
"""
    directed_measure(domain; order = 8)

`∫ dX`. For a plane area it is the area times the unit bivector of the plane, and for a closed surface it is zero.
"""
directed_measure(d::IntegrationDomain; order::Order = 8) = integrate_directed((_, blade) -> blade, d; order)

"""
    Moments

The mass, the centroid and the second moments of a domain, see [`moments`](@ref):

- `mass`: `∫ ρ |dX|`, the length, area or volume if the density is 1;
- `centroid`: the centre of mass;
- `second_moment`: the matrix `∫ ρ (x - c)(x - c)ᵀ |dX|` for the centroid c.

[`second_moment_about`](@ref)`(m, p)` is the matrix for another point.
"""
struct Moments
    algebra::GeometricAlgebra
    mass::Float64
    centroid::Multivector
    second_moment::Matrix{Float64}
end
function Moments(ga::GeometricAlgebra, total::Matrix{Float64})
    mass = total[end, end]
    abs(mass) > 1e-14 * maximum(abs, total) || throw(ArgumentError("The mass is zero, so there is no centroid."))
    c = total[1:end-1, end] / mass
    s = total[1:end-1, 1:end-1] - mass * c * c'
    return Moments(ga, mass, vector(ga, c), (s + s') / 2)
end
"""
    moments(domain, density = nothing; signed = false, order = 8)

The mass, the centroid and the second moments as [`Moments`](@ref). The density is a function of the position, by default 1.

`signed = true` counts the volume of the pieces with the opposite orientation as negative, as the cone of a closed surface needs it. The domain must
then have the dimension of the space.
"""
function moments(d::IntegrationDomain, density = nothing; signed::Bool = false, order::Order = 8)
    ga = algebra(d)
    n = dimension(ga)
    n === nothing && throw(ArgumentError("The moments need an algebra with a fixed dimension."))
    signed && dimension(d) != n && throw(ArgumentError("Signed moments need a domain with the dimension of the space."))
    density === nothing && dimension(d) > 0 && all(c -> c isa SimplexCell, d.cells) && return mesh_moments(d, signed)
    scale = sqrt(abs(det(metric_matrix(ga))))
    return Moments(ga, integrate_directed(d; order) do x, blade
        w = signed ? blade[1:n] * scale : norm(blade)
        density === nothing || (w *= density(x))
        v = [to_vector(x, n); 1.0]
        w * v * v'
    end)
end
# ∫ x xᵀ over a simplex with the corners vᵢ and the size V is V (Σ vᵢ vᵢᵀ + s sᵀ) / ((m + 1)(m + 2)) with s = Σ vᵢ.
function mesh_moments(d::IntegrationDomain, signed::Bool)
    ga, m = algebra(d), dimension(d)
    metric = metric_matrix(ga)
    n = size(metric, 1)
    scale = sqrt(abs(det(metric)))
    total = zeros(n + 1, n + 1)
    for c in d.cells
        edges = c.corners[:, 2:end] .- c.corners[:, 1]
        content = (signed ? det(edges) * c.sign * scale : sqrt(abs(det(edges' * metric * edges)))) / factorial(float(m))
        x = [c.corners; ones(1, m + 1)]
        s = sum(x; dims = 2)
        total += content * (x * x' + s * s')
    end
    return Moments(ga, total / ((m + 1) * (m + 2)))
end
"""
    second_moment_about(m::Moments, p)

The matrix `∫ ρ (x - p)(x - p)ᵀ |dX|` for any point p.
"""
function second_moment_about(m::Moments, p::Multivector)
    d = to_vector(m.centroid - p, size(m.second_moment, 1))
    return m.second_moment + m.mass * d * d'
end
