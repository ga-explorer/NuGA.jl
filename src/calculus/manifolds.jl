# Curved surfaces of any dimension as vector manifolds: tangent spaces, derivatives of fields, and curvature.
#
# The definitions are those of Hestenes and Sobczyk, "Clifford Algebra to Geometric Calculus", chapters 4 and 5.

const SINGULAR = 1e-12

is_singular(a::AbstractMatrix) = (s = svdvals(a); !isempty(s) && !(s[end] > SINGULAR * s[1]))
coefficient_rate(x::AnyJet, k) = derivative(x, k)
coefficient_rate(x, k) = 0.0   # a constant

"""
    VectorManifold

A surface of any dimension in the vectors of a geometric algebra, given by a parametrisation or by equations; see
[`manifold_from_parametrization`](@ref) and [`manifold_from_equations`](@ref). [`at`](@ref)`(surface, …)` is the geometry at one point, a
[`ManifoldPoint`](@ref):

```jldoctest
julia> using NuGA.Algebra, NuGA.Calculus

julia> ga = euclidean(GeometricAlgebra, 3);

julia> sphere = manifold_from_equations(x -> scalar_part(x * x) - 1);

julia> p = at(sphere, vector(ga, 0, 0, 1));

julia> sectional_curvature(p, tangent_vectors(p)...) ≈ 1
true
```

The functions work on numbers and multivectors that carry derivatives, so the results are exact up to rounding. The metric can be indefinite,
but the tangent space must not contain a null vector that is orthogonal to it. The cost grows as 2ⁿ, because fields are multivectors.
"""
struct VectorManifold{F}
    at::F
end
"""
    at(surface, coordinates...)
    at(surface, x)

The geometry at one point: the coordinates for a parametrisation, or the vector x for equations. For equations `f(x) = c` the surface goes
through the given point, so c is the value of f there.
"""
at(surface::VectorManifold, point...) = surface.at(point...)

function manifold_dimension(x::Multivector, n)
    d = n === nothing ? dimension(algebra(x)) : Int(n)
    d === nothing && throw(ArgumentError("The algebra has no fixed dimension; pass n."))
    is_zero(x) || is_k_vector(x, 1) || throw(ArgumentError("The points of a surface are vectors."))
    return d
end

"""
    manifold_from_parametrization(f, m; n = nothing)

The surface of the vectors `f(u_1, …, u_m)`. `n` is the dimension of the space, if the algebra has none.
"""
function manifold_from_parametrization(f, m::Integer; n = nothing)
    m >= 1 || throw(ArgumentError("The surface needs at least one dimension."))
    t = multilinear_truncation(2)
    second(u, i, j) = f((ScalarJet(t, [c, k == i, k == j, 0.0]) for (k, c) in enumerate(u))...)
    return VectorManifold() do u::Real...
        length(u) == m || throw(DimensionMismatch("Expected $m coordinates."))
        first_jet = second(u, 1, 1)
        x = value(first_jet)
        d = manifold_dimension(x, n)
        tangents, curves = zeros(d, m), zeros(d, m, m)
        for i in 1:m, j in i:m
            jet = i == j == 1 ? first_jet : second(u, i, j)
            i == j && (tangents[:, i] = to_vector(derivative(jet, 1), d))
            curves[:, i, j] = curves[:, j, i] = to_vector(derivative(jet, 3), d)
        end
        ManifoldPoint(x, tangents, curves, collect(Float64, u))
    end
end

"""
    manifold_from_equations(f; n = nothing)

The surface on which `f(x)` is constant. f returns a number or a list of numbers. Each number lowers the dimension of the surface by one, and
the gradients must be independent.
"""
function manifold_from_equations(f; n = nothing)
    evaluate(x) = (r = f(x); r isa Union{Tuple,AbstractVector} ? collect(Any, r) : Any[r])
    return VectorManifold() do x::Multivector
        d = manifold_dimension(x, n)
        ga = algebra(x)
        metric = metric_matrix(ga, d)
        values = evaluate(multivector_from_directions(x, vectors(ga, eye(d))))
        slopes = [Float64(coefficient_rate(v, k)) for v in values, k in 1:d]
        c = length(values)
        c < d || throw(ArgumentError("There are too many equations for a surface."))
        scale = norm.(eachrow(slopes))
        (any(iszero, scale) || is_singular(slopes ./ scale)) &&
            throw(GeometryError("The gradients of the equations are zero or dependent, so the surface has no tangent space."))
        is_singular(metric) && throw(GeometryError("The curvature of a surface needs a metric that is not degenerate."))
        normals = metric \ slopes'
        tangents = Matrix(qr(slopes').Q * eye(d))[:, c+1:end]
        det([normals tangents]) < 0 && (tangents[:, end] *= -1)
        gram = slopes * normals
        is_singular(gram ./ (scale * scale')) && throw(GeometryError("The tangent space contains a null vector that is orthogonal to it."))
        # A curve in the surface has f'' = 0, so the normal part of its acceleration follows from the second derivatives.
        weights = -normals / gram
        t, directions = multilinear_truncation(2), vectors(ga, tangents)
        m = d - c
        curves = zeros(d, m, m)
        for i in 1:m, j in i:m
            r = evaluate(MultivectorJet(t, [x, directions[i], directions[j], zero(x)]))
            curves[:, i, j] = curves[:, j, i] = weights * [Float64(coefficient_rate(v, 3)) for v in r]
        end
        ManifoldPoint(x, tangents, curves, nothing)
    end
end

"""
    ManifoldPoint

The tangent space and the curvature of a surface at one point, from [`at`](@ref).

Functions of a point: [`position`](@ref), [`dimension`](@ref NuGA.Algebra.dimension), [`tangent_blade`](@ref), [`tangent_vectors`](@ref),
[`reciprocal_vectors`](@ref), [`gram_matrix`](@ref), [`normal_vector`](@ref), `project(point, X)`, [`directional_derivative`](@ref),
[`vector_derivative`](@ref), [`gradient`](@ref), [`divergence`](@ref), [`curl`](@ref), [`laplacian`](@ref), and the curvatures.

Arguments that are vectors are projected onto the tangent space first. A field is a function of the position vector x. On a surface with a
parametrisation it can also be a function of the coordinates, with `of_coordinates = true`.
"""
struct ManifoldPoint
    position::Multivector
    coordinates::Union{Nothing,Vector{Float64}}
    tangents::Matrix{Float64}
    metric::Matrix{Float64}
    gram::Matrix{Float64}
    inverse::Matrix{Float64}
    reciprocal::Matrix{Float64}
    christoffel::Array{Float64,3}   # (k, i, j)
    second::Array{Float64,3}        # (coordinate, i, j): the second fundamental form
    curves::Array{Float64,3}
    volume::Float64
    tangent_blade::Multivector
    blade_inverse::Multivector
end
function ManifoldPoint(x::Multivector, tangents::Matrix{Float64}, curves::Array{Float64,3}, coordinates)
    ga = algebra(x)
    n, m = size(tangents)
    metric = Matrix{Float64}(metric_matrix(ga, n))
    gram = tangents' * metric * tangents
    scale = norm.(eachcol(tangents))
    (any(iszero, scale) || is_singular(tangents ./ scale')) &&
        throw(GeometryError("The tangent vectors are dependent at this point, so the surface has no tangent space there."))
    is_singular(gram ./ (scale * scale')) && throw(GeometryError("The tangent space contains a null vector that is orthogonal to it."))
    gram = (gram + gram') / 2
    inverse = inv(gram)
    inverse = (inverse + inverse') / 2
    reciprocal = tangents * inverse
    # The tangent parts of the accelerations are the Christoffel symbols, the normal parts the second fundamental form.
    flat = reshape(curves, n, m * m)
    christoffel = (metric * reciprocal)' * flat
    second = reshape(flat - tangents * christoffel, n, m, m)
    volume = sqrt(abs(det(gram)))
    blade = outer_product(ga, vectors(ga, tangents)) / volume
    return ManifoldPoint(x, coordinates, tangents, metric, gram, inverse, reciprocal, reshape(christoffel, m, m, m), second, curves, volume,
        blade, reverse(blade) / norm_squared(blade))
end
Base.broadcastable(p::ManifoldPoint) = Ref(p)
Base.show(io::IO, p::ManifoldPoint) = print(io, "ManifoldPoint(", p.position, ", dimension = ", dimension(p), ")")

# ---------------------------------------------------------------------------------------------------- tangent space

"""The position vector of a point of a surface."""
Base.position(p::ManifoldPoint) = p.position
algebra(p::ManifoldPoint) = algebra(p.position)
"""The dimension of the surface."""
dimension(p::ManifoldPoint) = size(p.tangents, 2)
"""The unit blade of the tangent space, with the orientation of the coordinates. For equations it has the orientation in which the gradients
and the tangent blade together give the orientation of the space."""
tangent_blade(p::ManifoldPoint) = p.tangent_blade
"""A basis of the tangent space: the derivatives by the coordinates, or for equations an orthonormal basis in the Euclidean metric."""
tangent_vectors(p::ManifoldPoint) = vectors(algebra(p), p.tangents)
"""The reciprocal vectors of [`tangent_vectors`](@ref)."""
reciprocal_vectors(p::ManifoldPoint) = vectors(algebra(p), p.reciprocal)
"""The metric of the surface in the basis [`tangent_vectors`](@ref)."""
gram_matrix(p::ManifoldPoint) = copy(p.gram)
"""The unit normal N of a hypersurface. `N ∧ tangent_blade` has the orientation of the space."""
normal_vector(p::ManifoldPoint) = vector(algebra(p), normal_coordinates(p))
function normal_coordinates(p::ManifoldPoint)
    n, m = size(p.tangents)
    m == n - 1 || throw(ArgumentError("Only a hypersurface has one normal."))
    q = Matrix(qr(p.tangents).Q * eye(n))[:, end]   # the Euclidean complement of the tangent vectors is M N
    v = p.metric \ q
    v /= sqrt(abs(dot(v, p.metric, v)))
    return det([v p.tangents]) < 0 ? -v : v
end
normal_coordinates(p::ManifoldPoint, ::Nothing) = normal_coordinates(p)
normal_coordinates(p::ManifoldPoint, normal::Multivector) = to_vector(normal, size(p.tangents, 1))
"""
    project(point, X)

The projection of a multivector onto the tangent space of a surface.
"""
project(p::ManifoldPoint, x::Multivector) = lcp(x, p.tangent_blade) * p.blade_inverse
project(p::ManifoldPoint, x::Real) = project(p, scalar(algebra(p), x))
# The components of the tangent part of a vector in the basis of the tangent vectors
components(p::ManifoldPoint, a::Multivector) = components(p, to_vector(a, size(p.tangents, 1)))
components(p::ManifoldPoint, a::AbstractVector{<:Real}) = p.reciprocal' * (p.metric * a)

# ------------------------------------------------------------------------------------------------- derivatives of fields

# The field on a curve or surface in the manifold. `first` has pairs of a coefficient and a tangent vector.
function evaluate_field(p::ManifoldPoint, field, t::Truncation, first, mixed, of_coordinates::Bool)
    if of_coordinates
        p.coordinates === nothing && throw(ArgumentError("A surface given by equations has no coordinates."))
        return field(map(enumerate(p.coordinates)) do (k, u)
            c = zeros(length(t))
            c[1] = u
            for (index, i) in first
                c[index] = k == i
            end
            ScalarJet(t, c)
        end...)
    end
    c = fill(zero(p.position), length(t))
    c[1] = p.position
    for (index, i) in first
        c[index] = vector(algebra(p), p.tangents[:, i])
    end
    mixed === nothing || (c[4] = vector(algebra(p), mixed))
    return field(MultivectorJet(t, c))
end
function field_rates(p::ManifoldPoint, field, of_coordinates)
    m = dimension(p)
    r = evaluate_field(p, field, direction_truncation(m), [(i + 1, i) for i in 1:m], nothing, of_coordinates)
    return [coefficient_rate(r, i) for i in 1:m]
end
"""
    directional_derivative(point, field, a; covariant = false, of_coordinates = false)

`a·∂F`, the derivative of a field along a tangent vector. `covariant = true` projects it onto the tangent space.
"""
function directional_derivative(p::ManifoldPoint, field, a; covariant::Bool = false, of_coordinates::Bool = false)
    total = foldl(+, (c * d for (c, d) in zip(components(p, a), field_rates(p, field, of_coordinates))); init = zero(p.position))
    return covariant ? project(p, total) : total
end
function vector_derivative(p::ManifoldPoint, field; part::Symbol = :full, covariant::Bool = false, of_coordinates::Bool = false)
    product = part_product(part)
    rates = field_rates(p, field, of_coordinates)
    total = foldl(+, (product(up, as_factor(up, d)) for (up, d) in zip(reciprocal_vectors(p), rates)); init = zero(p.position))
    return covariant ? project(p, total) : total
end
gradient(p::ManifoldPoint, field; of_coordinates::Bool = false) = vector_derivative(p, field; of_coordinates)
divergence(p::ManifoldPoint, field; of_coordinates::Bool = false) = vector_derivative(p, field; part = :inner, covariant = true, of_coordinates)
curl(p::ManifoldPoint, field; of_coordinates::Bool = false) = vector_derivative(p, field; part = :outer, covariant = true, of_coordinates)
function laplacian(p::ManifoldPoint, field; of_coordinates::Bool = false)
    m, t = dimension(p), multilinear_truncation(2)
    first, total, is_number = Any[], 0.0, false
    for i in 1:m, j in i:m
        r = evaluate_field(p, field, t, [(2, i), (3, j)], p.curves[:, i, j], of_coordinates)
        is_number = !(r isa Union{MultivectorJet,Multivector})
        total += p.inverse[i, j] * (i == j ? 1.0 : 2.0) * coefficient_rate(r, 3)
        i == j && push!(first, coefficient_rate(r, 1))
    end
    contracted = [sum(p.christoffel[k, :, :] .* p.inverse) for k in 1:m]
    is_number && return total - dot(contracted, Float64.(first))
    first = [as_factor(p.position, d) for d in first]
    for (c, d) in zip(contracted, first)
        total -= c * d
    end
    # The projection turns with the tangent space: P ∂_i (P ∂_j F) = P ∂_i ∂_j F + P (∂_i P) ∂_j F.
    square = norm_squared(p.tangent_blade)
    for i in 1:m
        up = sum(p.inverse[i, j] * first[j] for j in 1:m)
        rate = blade_rate(p, eye(m)[:, i])
        total += lcp(up, rate) * p.blade_inverse + lcp(up, p.tangent_blade) * (reverse(rate) / square)
    end
    return project(p, total)
end
# Σ_i a_i second[:, i, j] as column j
turned(p::ManifoldPoint, a) = sum(a[i] * p.second[:, i, :] for i in eachindex(a))
# The derivative of the unit tangent blade along the tangent vector with components a
function blade_rate(p::ManifoldPoint, a)
    ga, moved = algebra(p), turned(p, a)
    return sum(1:dimension(p)) do j
        columns = copy(p.tangents)
        columns[:, j] = moved[:, j]
        outer_product(ga, vectors(ga, columns))
    end / p.volume
end

# --------------------------------------------------------------------------------------------------------- curvature

normal_form(p::ManifoldPoint, v) = (m = dimension(p); reshape((p.metric * v)' * reshape(p.second, :, m * m), m, m))
"""
    second_fundamental_form(point, a, b)

The normal part of the derivative along a of a tangent field with the value b. It is symmetric.
"""
second_fundamental_form(p::ManifoldPoint, a, b) = vector(algebra(p), turned(p, components(p, a)) * components(p, b))
"""
    shape_bivector(point, a)

`S(a) = I⁻¹ a·∂I` for the unit tangent blade I: the angular velocity of the tangent space along a. The second fundamental form of a and b is
`b·S(a)`.
"""
shape_bivector(p::ManifoldPoint, a) = grade(p.blade_inverse * blade_rate(p, components(p, a)), 2)
"""
    shape_operator(point, a, normal = nothing)

The tangent part of `-a·∂N` for a field N of normal vectors, by default the unit normal of a hypersurface. Its inner product with a tangent
vector b is `N·second_fundamental_form(a, b)`.
"""
shape_operator(p::ManifoldPoint, a, normal = nothing) =
    vector(algebra(p), p.reciprocal * (normal_form(p, normal_coordinates(p, normal)) * components(p, a)))
"""
    principal_curvatures(point, normal = nothing) -> (values, directions)

The eigenvalues of the shape operator from the largest to the smallest, and the orthogonal unit vectors of the principal directions. The
metric of the surface must be positive definite.
"""
function principal_curvatures(p::ManifoldPoint, normal = nothing)
    v = normal_coordinates(p, normal)
    eigvals(Symmetric(p.gram))[1] > 0 || throw(ArgumentError("The principal curvatures need a surface with a positive definite metric."))
    factor = cholesky(Symmetric(p.inverse)).L
    form = factor' * normal_form(p, v) * factor
    s = eigen(Symmetric((form + form') / 2))
    return (values = reverse(s.values), directions = vectors(algebra(p), p.tangents * (factor * s.vectors[:, end:-1:1])))
end
curvature_trace(p::ManifoldPoint) = reshape(p.second, size(p.tangents, 1), :) * vec(p.inverse)
"""The mean of the second fundamental form, a normal vector. It is zero on a minimal surface."""
mean_curvature_vector(p::ManifoldPoint) = vector(algebra(p), curvature_trace(p) / dimension(p))
"""
    mean_curvature(point, normal = nothing)

The mean of the principal curvatures.
"""
mean_curvature(p::ManifoldPoint, normal = nothing) = dot(curvature_trace(p), p.metric, normal_coordinates(p, normal)) / dimension(p)
"""
    curvature_bivector(point, a, b)

The Riemann curvature as a linear map Ω of bivectors: `(∇_a ∇_b - ∇_b ∇_a) c = Ω(a∧b)·c` for constant coordinates. On a sphere with the
radius r it is `a∧b / r²`.
"""
function curvature_bivector(p::ManifoldPoint, a, b)
    w = turned(p, components(p, a))' * p.metric * turned(p, components(p, b))
    w = p.reciprocal * (w - w') * p.reciprocal'
    return bivector(algebra(p), (w - w') / 2)
end
"""
    sectional_curvature(point, a, b)

The curvature of the surface in the plane of two tangent vectors. For a surface of dimension 2 it is the Gaussian curvature.
"""
function sectional_curvature(p::ManifoldPoint, a, b)
    x, y = components(p, a), components(p, b)
    xx, xy, yy = turned(p, x) * x, turned(p, x) * y, turned(p, y) * y
    g = p.gram
    area = dot(x, g, x) * dot(y, g, y) - dot(x, g, y)^2
    abs(area) > SINGULAR * dot(x, x) * dot(y, y) * maximum(abs, g)^2 ||
        throw(GeometryError("The sectional curvature needs two vectors that span a plane that is not degenerate."))
    return (dot(xx, p.metric, yy) - dot(xy, p.metric, xy)) / area
end
function ricci_matrix(p::ManifoldPoint)
    m = dimension(p)
    trace, second = curvature_trace(p), p.second
    lowered = reshape(p.metric * reshape(second, :, m * m), :, m, m)
    return [dot(trace, lowered[:, i, j]) - sum(dot(second[:, i, k], lowered[:, j, l]) * p.inverse[k, l] for k in 1:m, l in 1:m) for i in 1:m, j in 1:m]
end
"""
    ricci_curvature(point, a, b = a)

The Ricci curvature `Ric(a, b)`.
"""
ricci_curvature(p::ManifoldPoint, a, b = a) = dot(components(p, a), ricci_matrix(p), components(p, b))
"""The trace of the Ricci curvature. For a surface of dimension 2 it is twice the Gaussian curvature."""
scalar_curvature(p::ManifoldPoint) = sum(ricci_matrix(p) .* p.inverse)
