# Differential forms: an alternating form at every point of a flat space.

"""
    DifferentialForm(space, degree, components)
    DifferentialForm(space, degree, [(i, j, …) => f, …])
    DifferentialForm(ω::AlternatingForm)

An alternating form of a fixed degree at every point.

`components` is a function of the position vector that returns the components as the coefficients of a k-vector, see [`AlternatingForm`](@ref), or a number
for the degree 0. Like the functions for the derivatives of `NuGA.Calculus`, it must also work on multivectors with derivatives. So the exterior derivative
is exact, and it can be applied again. A list of pairs gives `Σ f(x) dxⁱ ∧ dxʲ ∧ …`, where f is a function or a number. For `y dx - x dy` this is
`[1 => x -> x[2], 2 => x -> -x[1]]`. An [`AlternatingForm`](@ref) gives the same form at every point.

`ω(x)` is the alternating form at the point x. The forms can be added, and multiplied by numbers and functions. The exterior derivative, the wedge product
`∧`, the pullback and the integral do not need a metric. Only the codifferential, the Laplacian, the Hodge dual and the conversions from and to fields do.
Forms have up to 2ⁿ components, so they are for small dimensions.

# Examples
```jldoctest
julia> using NuGA.Algebra, NuGA.Calculus, NuGA.Forms

julia> ga = euclidean(GeometricAlgebra, 2);

julia> ω = DifferentialForm(ga, 1, [1 => x -> -x[2], 2 => x -> x[1]]);

julia> disk = parametrized_domain((r, t) -> r * vector(ga, 2, 0) * cos(t) + r * vector(ga, 0, 1) * sin(t), [(0, 1), (0, 2π)]; periodic = [false, true]);

julia> integrate(ω, boundary(disk)) ≈ integrate(exterior_derivative(ω), disk) ≈ 4π
true
```
"""
struct DifferentialForm
    algebra::GeometricAlgebra
    degree::Int
    components::Any
    function DifferentialForm(space, degree::Integer, components)
        ga = as_algebra(space)
        n = dimension(ga)
        n === nothing && throw(ArgumentError("Differential forms need an algebra with a fixed dimension."))
        0 <= degree <= n || throw(ArgumentError("The degree is between 0 and the dimension."))
        return new(ga, degree, components isa AbstractVector{<:Pair} ? sum_of_components(ga, degree, components) : components)
    end
end
function sum_of_components(ga, degree, pairs)
    terms = [(AlternatingForm(ga, degree, [i => 1.0]).components, c) for (i, c) in pairs]
    return x -> foldl(+, (blade * (c isa Real ? c : c(x)) for (blade, c) in terms); init = scalar(ga, 0.0))
end
DifferentialForm(a::AlternatingForm) = DifferentialForm(algebra(a), a.degree, _ -> a.components)
"""
    form_of_field(space, degree, F)

The form of a field of k-vectors by the inner product. For a vector field F it is `v ↦ F·v`, and its integral along a curve is the work of F.
"""
form_of_field(space, degree::Integer, field) = (ga = as_algebra(space); DifferentialForm(ga, degree, x -> lower_indices(as_components(ga, field(x)))))
"""
    flux_form(space, F)

The form of degree n - 1 whose integral over a hypersurface is the flux of a vector field: `∫_∂V flux = ∫_V ∂·F vol`.

A surface has the orientation of its normal N if N followed by its tangent vectors has the orientation of the space.
"""
function flux_form(space, field)
    ga = as_algebra(space)
    volume = volume_components(ga)
    return DifferentialForm(ga, dimension(ga) - 1, x -> elcp(field(x), volume))
end

Algebra.algebra(a::DifferentialForm) = a.algebra
degree(a::DifferentialForm) = a.degree
Base.broadcastable(a::DifferentialForm) = Ref(a)
Base.show(io::IO, a::DifferentialForm) = print(io, "DifferentialForm(degree = ", a.degree, ", dimension = ", dimension(a.algebra), ")")

as_components(ga, c::Real) = scalar(ga, c)
as_components(ga, c::ScalarJet) = scalar_to_multivector(ga, c)
as_components(_, c::AnyMultivector) = c
"""
    components_at(ω::DifferentialForm, x)

The components at x, a k-vector. The point may carry derivatives, and then the result does.
"""
components_at(a::DifferentialForm, x) = as_components(a.algebra, a.components(x))
(a::DifferentialForm)(x::Multivector) = AlternatingForm(components_at(a, x), a.degree)

with_components(f, a::DifferentialForm, degree = a.degree) = DifferentialForm(a.algebra, degree, f)
function same_kind(a::DifferentialForm, b::DifferentialForm)
    dimension(a.algebra) == dimension(b.algebra) && a.degree == b.degree || throw(ArgumentError("The forms have different degrees or dimensions."))
end
Base.:+(a::DifferentialForm, b::DifferentialForm) = (same_kind(a, b); with_components(x -> components_at(a, x) + components_at(b, x), a))
Base.:-(a::DifferentialForm) = with_components(x -> -components_at(a, x), a)
Base.:-(a::DifferentialForm, b::DifferentialForm) = a + (-b)
Base.:*(a::DifferentialForm, factor) = with_components(x -> components_at(a, x) * (factor isa Real ? factor : factor(x)), a)
Base.:*(factor, a::DifferentialForm) = a * factor
function ∧(a::DifferentialForm, b::DifferentialForm)
    k, n = a.degree + b.degree, dimension(a.algebra)
    k > n && return with_components(_ -> scalar(a.algebra, 0.0), a, n)
    return with_components(x -> op(components_at(a, x), components_at(b, x)), a, k)
end
function interior_product(field, a::DifferentialForm)
    a.degree > 0 || throw(ArgumentError("A form of degree 0 has no interior product."))
    return with_components(x -> elcp(field isa Multivector ? field : field(x), components_at(a, x)), a, a.degree - 1)
end

# -------------------------------------------------------------------------------------------------------- derivatives

units(ga) = vectors(ga, eye(dimension(ga)))
# The derivatives of the components by the coordinates
rates(a::DifferentialForm, x) = directional(y -> components_at(a, y), x, units(a.algebra))
derivative_components(a::DifferentialForm, slopes) = foldl(+, (op(e, r) for (e, r) in zip(units(a.algebra), slopes)))
"""
    exterior_derivative(ω)

`dω`. By Stokes' theorem its integral over a domain is the integral of ω over the boundary. `d(dω) = 0`.
"""
function exterior_derivative(a::DifferentialForm)
    n = dimension(a.algebra)
    a.degree == n && return with_components(_ -> scalar(a.algebra, 0.0), a)
    return with_components(x -> derivative_components(a, rates(a, x)), a, a.degree + 1)
end
"""
    codifferential(ω)

`δω`, of degree k - 1. For the form of a vector field F it is `-∂·F`. It is the adjoint of d.
"""
function codifferential(a::DifferentialForm)
    a.degree == 0 && return with_components(_ -> 0.0, a)
    rows = inverse_metric_rows(a.algebra)
    return with_components(x -> -foldl(+, (elcp(up, r) for (up, r) in zip(rows, rates(a, x)))), a, a.degree - 1)
end
"""
    laplacian(ω::DifferentialForm)

`∂²ω = -(dδ + δd)ω`, the Laplacian of every component. It has the sign of the usual Laplacian of functions.
"""
function laplacian(a::DifferentialForm)
    a.degree == 0 && return -codifferential(exterior_derivative(a))
    first = exterior_derivative(codifferential(a))
    return -(a.degree == dimension(a.algebra) ? first : first + codifferential(exterior_derivative(a)))
end
hodge_dual(a::DifferentialForm) = with_components(x -> hodge_components(components_at(a, x)), a, dimension(a.algebra) - a.degree)
"""
    to_field(ω::DifferentialForm)

The field of k-vectors, a function of the position, whose [`form_of_field`](@ref) is ω.
"""
to_field(a::DifferentialForm) = x -> raise_indices(components_at(a, x))
"""
    pull_back(f, space, ω::DifferentialForm)

`f*ω` along a map `y ↦ f(y)` from the given space or algebra, such as a change of coordinates. The integral of `f*ω` over a domain is the integral of ω over
the image of the domain.
"""
function pull_back(f, space, a::DifferentialForm)
    ga = as_algebra(space)
    n, m = dimension(a.algebra), dimension(ga)
    a.degree <= m || throw(ArgumentError("The pullback is zero, because the degree is larger than the dimension of the space of y."))
    basis = units(ga)
    return DifferentialForm(ga, a.degree, function (y)
        r = Evaluation(f, direction_truncation(m), (y,), [collect(enumerate(basis))])
        columns = [derivative_of(r, j) for j in 1:m]
        rows = [foldl(+, (e * c[i] for (e, c) in zip(basis, columns))) for i in 1:n]
        return outermorphism_of(rows, components_at(a, derivative_of(r, 0)))
    end)
end

# ---------------------------------------------------------------------------------------------------------- integrals

function integrand(a::DifferentialForm, d::IntegrationDomain)
    dimension(d) == a.degree && dimension(algebra(d)) == dimension(a.algebra) ||
        throw(ArgumentError("A form of degree $(a.degree) needs a domain with $(a.degree) dimensions in the same space."))
    return (x, blade) -> evaluate_components(components_at(a, x), blade)
end
"""
    integrate(ω::DifferentialForm, domain; order = 8)

`∫ ω` over an oriented domain with the dimension of the degree.
"""
integrate(a::DifferentialForm, d::IntegrationDomain; options...) = integrate_directed(integrand(a, d), d; options...)
integrate_adaptive(a::DifferentialForm, d::IntegrationDomain; options...) = integrate_directed_adaptive(integrand(a, d), d; options...)
"""
    is_closed(ω, points; tolerance = 1e-10)

Whether `dω` is zero at the given points, relative to the size of ω and its derivatives. This is a test at these points and not a proof.
"""
is_closed(a::DifferentialForm, points; tolerance::Real = 1e-10) = all(points) do x
    slopes = rates(a, x)
    enorm(derivative_components(a, slopes)) <= tolerance * (enorm(components_at(a, x)) + sum(enorm, slopes))
end
"""
    potential(ω, center = origin; order = 16)

A form α with `dα = ω` for a closed form ω, by the formula of Poincaré. For the form of a conservative field it is the potential with the value 0 at the
center.

ω must be closed and smooth on all segments from the center to the points of interest. α is an integral over the segment with the given number of Gauss nodes,
so it is exact if the components are polynomials with a degree up to `2order - k`.
"""
function potential(a::DifferentialForm, center::Union{Nothing,Multivector} = nothing; order::Integer = 16)
    k = a.degree
    k > 0 || throw(ArgumentError("A form of degree 0 has no potential."))
    c, rule = center === nothing ? scalar(a.algebra, 0.0) : center, gauss_legendre_rule(order)
    return with_components(a, k - 1) do x
        d = x - c
        foldl(+, (elcp(d, components_at(a, c + d * t)) * (w * t^(k - 1)) for (t, w) in zip(rule.nodes, rule.weights)))
    end
end
"""
    inertia_form(space, m::Moments, point = m.centroid)

The inertia as a [`BilinearForm`](@ref) J of a Euclidean space with three dimensions: `J(ω, ω)/2` is the energy of the rotation with the angular velocity ω
about the point.
"""
function inertia_form(space::Space, m::Moments, point::Multivector = m.centroid)
    size(m.second_moment) == (3, 3) && metric_matrix(m.algebra) == I ||
        throw(ArgumentError("The inertia for an axis exists in three Euclidean dimensions; use second_moment in other spaces."))
    s = second_moment_about(m, point)
    return BilinearForm(space, tr(s) * I(3) - s)
end
