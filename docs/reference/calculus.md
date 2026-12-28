# NuGA.Calculus: derivatives, curved surfaces and integrals

Written by `docs/make_reference.jl` from the docstrings.

- [`src/calculus/integration.jl`](#srccalculusintegrationjl)
- [`src/calculus/manifolds.jl`](#srccalculusmanifoldsjl)
- [`src/calculus/multivector_jet.jl`](#srccalculusmultivector_jetjl)
- [`src/calculus/operators.jl`](#srccalculusoperatorsjl)
- [`src/calculus/quadrature.jl`](#srccalculusquadraturejl)
- [`src/calculus/scalar_jet.jl`](#srccalculusscalar_jetjl)
- [`src/calculus/spaces/geodesics.jl`](#srccalculusspacesgeodesicsjl)
- [`src/calculus/spaces/operators.jl`](#srccalculusspacesoperatorsjl)
- [`src/calculus/spaces/rates.jl`](#srccalculusspacesratesjl)
- [`src/calculus/spaces/sensitivity.jl`](#srccalculusspacessensitivityjl)
- [`src/calculus/spaces/tangents.jl`](#srccalculusspacestangentsjl)
- [`src/calculus/truncation.jl`](#srccalculustruncationjl)

## src/calculus/integration.jl

Oriented curves, surfaces and solids as domains of integration.

### IntegralEstimate

    IntegralEstimate

An integral with an estimate of its error. The fields are `value`, `error`, `evaluations`, the number of points at which the function was evaluated,
and `converged`, whether the error is within the tolerance. The error compares every piece with its parts, so it is usually much larger than the real
error.

### IntegrationDomain

    IntegrationDomain

A sum of oriented pieces of the same dimension: points, curves, surfaces or solids in the vectors of an algebra.

Create one with `parametrized_domain`, `curve_domain`, `simplex_domain`, `polyline_domain`, `box_domain` or
`mesh_domain`. The domains can be added, subtracted and reversed with `+` and `-`. A minus sign reverses the orientation. The order of the
parameters of a piece gives its orientation, and `boundary` has the orientation of Stokes' theorem.

In the functions for domains, `order` is the number of Gauss nodes for every coordinate, or a vector with a number for each of them. A periodic
coordinate gets four times as many nodes at equal distances.

### parametrized_domain

    parametrized_domain(f, bounds; periodic = false, simplex = false)

The points `f(u₁, …, uₘ)` for coordinates between the given bounds, such as `[(0, 1), (0, 2π)]`. f returns a vector of a geometric algebra.

`periodic` says which coordinates close on themselves, as an angle does. They have no boundary. `simplex = true` keeps only the points with
`Σ (uᵢ - aᵢ)/(bᵢ - aᵢ) ≤ 1`.

### curve_domain

    curve_domain(f, start, stop; periodic = false)

The curve `f(t)` from start to stop.

### mesh_domain

    mesh_domain(ga, points, simplices)

A mesh of segments, triangles or tetrahedra. Each column of `points` has the coordinates of one point, and `simplices` is a list with the numbers of
the corners of each element, counted from 1. The order of the corners gives the orientation.

### simplex_domain

    simplex_domain(points)

The point, segment, triangle, tetrahedron … with the given corners, in this order.

### polyline_domain

    polyline_domain(points; closed = false)

The segments from each point to the next one.

### box_domain

    box_domain(corner, edges)

The parallelepiped with the given corner and edges, such as a rectangle or a brick.

### boundary

    boundary(domain)

The oriented boundary, or `nothing` if the domain has none. Elements of a mesh lose the faces that they share.

### cone

    cone(domain, apex)

All segments from a point to a domain. The cone of a closed surface with outward orientation is the solid inside: parts that the segments cover twice
have opposite signs, so the apex can be anywhere. For a domain D of dimension m > 0 the boundary of the cone is D minus the cone of the boundary of D.

### integrate

    integrate(f, domain; order = 8)

`∫ f(x) |dX|`, the integral of a field with the length, area or volume. f returns a number, a multivector or an array.

The size of a piece is always positive, so the orientation does not matter. For the boundary points of a curve, use `integrate_directed`.

### integrate_directed

    integrate_directed(f, domain; order = 8)

`∫ f(x, dX)` of a function that is linear in the directed measure dX, a blade of the tangent space.

Examples are `(x, dx) -> sp(F(x), dx)` for the work of a force and `(x, dS) -> dS * F(x)`. The fundamental theorem says that the integral of
`f(x, dS)` over the boundary is the integral of `Σᵢ ∂ᵢ f(x, eⁱ ⌋ dX)` over the domain, where the derivative ∂ᵢ does not act on dX. For points,
dX is the sign of the point.

### integrate_adaptive

    integrate_adaptive(f, domain; relative_tolerance = 1e-10, absolute_tolerance = 1e-14, order = 8, max_evaluations = 200_000)

As `integrate`, with pieces that are cut until the estimated error is within the tolerance. Use it for functions that change fast in a small
region or that are not smooth. The result is an `IntegralEstimate`.

### integrate_directed_adaptive

    integrate_directed_adaptive(f, domain; …)

As `integrate_directed`, with the options of `integrate_adaptive`.

### measure

    measure(domain; order = 8)

The length, area or volume. For points it is their number.

### directed_measure

    directed_measure(domain; order = 8)

`∫ dX`. For a plane area it is the area times the unit bivector of the plane, and for a closed surface it is zero.

### Moments

    Moments

The mass, the centroid and the second moments of a domain, see `moments`:

- `mass`: `∫ ρ |dX|`, the length, area or volume if the density is 1;
- `centroid`: the centre of mass;
- `second_moment`: the matrix `∫ ρ (x - c)(x - c)ᵀ |dX|` for the centroid c.

`second_moment_about``(m, p)` is the matrix for another point.

### moments

    moments(domain, density = nothing; signed = false, order = 8)

The mass, the centroid and the second moments as `Moments`. The density is a function of the position, by default 1.

`signed = true` counts the volume of the pieces with the opposite orientation as negative, as the cone of a closed surface needs it. The domain must
then have the dimension of the space.

### second_moment_about

    second_moment_about(m::Moments, p)

The matrix `∫ ρ (x - p)(x - p)ᵀ |dX|` for any point p.

## src/calculus/manifolds.jl

Curved surfaces of any dimension as vector manifolds: tangent spaces, derivatives of fields, and curvature.

### VectorManifold

    VectorManifold

A surface of any dimension in the vectors of a geometric algebra, given by a parametrisation or by equations; see
`manifold_from_parametrization` and `manifold_from_equations`. `at``(surface, …)` is the geometry at one point, a
`ManifoldPoint`:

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

### at

    at(surface, coordinates...)
    at(surface, x)

The geometry at one point: the coordinates for a parametrisation, or the vector x for equations. For equations `f(x) = c` the surface goes
through the given point, so c is the value of f there.

### manifold_from_parametrization

    manifold_from_parametrization(f, m; n = nothing)

The surface of the vectors `f(u_1, …, u_m)`. `n` is the dimension of the space, if the algebra has none.

### manifold_from_equations

    manifold_from_equations(f; n = nothing)

The surface on which `f(x)` is constant. f returns a number or a list of numbers. Each number lowers the dimension of the surface by one, and
the gradients must be independent.

### ManifoldPoint

    ManifoldPoint

The tangent space and the curvature of a surface at one point, from `at`.

Functions of a point: `position`, `dimension`, `tangent_blade`, `tangent_vectors`,
`reciprocal_vectors`, `gram_matrix`, `normal_vector`, `project(point, X)`, `directional_derivative`,
`vector_derivative`, `gradient`, `divergence`, `curl`, `laplacian`, and the curvatures.

Arguments that are vectors are projected onto the tangent space first. A field is a function of the position vector x. On a surface with a
parametrisation it can also be a function of the coordinates, with `of_coordinates = true`.

### tangent_blade

The unit blade of the tangent space, with the orientation of the coordinates. For equations it has the orientation in which the gradients
and the tangent blade together give the orientation of the space.

### tangent_vectors

A basis of the tangent space: the derivatives by the coordinates, or for equations an orthonormal basis in the Euclidean metric.

### reciprocal_vectors

The reciprocal vectors of `tangent_vectors`.

### gram_matrix

The metric of the surface in the basis `tangent_vectors`.

### normal_vector

The unit normal N of a hypersurface. `N ∧ tangent_blade` has the orientation of the space.

### directional_derivative

    directional_derivative(point, field, a; covariant = false, of_coordinates = false)

`a·∂F`, the derivative of a field along a tangent vector. `covariant = true` projects it onto the tangent space.

### second_fundamental_form

    second_fundamental_form(point, a, b)

The normal part of the derivative along a of a tangent field with the value b. It is symmetric.

### shape_bivector

    shape_bivector(point, a)

`S(a) = I⁻¹ a·∂I` for the unit tangent blade I: the angular velocity of the tangent space along a. The second fundamental form of a and b is
`b·S(a)`.

### shape_operator

    shape_operator(point, a, normal = nothing)

The tangent part of `-a·∂N` for a field N of normal vectors, by default the unit normal of a hypersurface. Its inner product with a tangent
vector b is `N·second_fundamental_form(a, b)`.

### principal_curvatures

    principal_curvatures(point, normal = nothing) -> (values, directions)

The eigenvalues of the shape operator from the largest to the smallest, and the orthogonal unit vectors of the principal directions. The
metric of the surface must be positive definite.

### mean_curvature_vector

The mean of the second fundamental form, a normal vector. It is zero on a minimal surface.

### mean_curvature

    mean_curvature(point, normal = nothing)

The mean of the principal curvatures.

### curvature_bivector

    curvature_bivector(point, a, b)

The Riemann curvature as a linear map Ω of bivectors: `(∇_a ∇_b - ∇_b ∇_a) c = Ω(a∧b)·c` for constant coordinates. On a sphere with the
radius r it is `a∧b / r²`.

### sectional_curvature

    sectional_curvature(point, a, b)

The curvature of the surface in the plane of two tangent vectors. For a surface of dimension 2 it is the Gaussian curvature.

    sectional_curvature(start, a, b)

The curvature of the manifold of subspaces at the blade `start` in the plane of the tangent bivectors a and b.

The length of a tangent bivector is the root of the sum of the squared angles, so the planes in a space of dimension n have curvatures from 0 to 2, and
the lines have the curvature 1.

### ricci_curvature

    ricci_curvature(point, a, b = a)

The Ricci curvature `Ric(a, b)`.

### scalar_curvature

The trace of the Ricci curvature. For a surface of dimension 2 it is twice the Gaussian curvature.

## src/calculus/multivector_jet.jl

Multivectors that carry their derivatives.

### MultivectorJet

    MultivectorJet(truncation, coefficients)

An immutable multivector with its derivatives, stored as the coefficients of a truncated series.

A function written with the functions and operators of `Multivector` also accepts a jet, and then
returns its value together with its exact derivatives. The products follow the product rule `A∗∂(FG) = (A∗∂F)G + F(A∗∂G)`, with the
order of the factors kept. Results that are numbers are `ScalarJet`s.

Create one with `multivector_variable`, `multivector_from_directions` or `constant_jet`.

### multivector_variable

`X + t·A` up to the given order in t.

### multivector_from_directions

`X + Σ t_i·directions[i]` to first order.

### scalar_to_multivector

The jet of a number as a multivector of grade 0.

### map_linear

    map_linear(f, jet)

The image under a fixed **linear** map, such as a `LinearMap`. The map is applied to every coefficient, so the result is
wrong for a function that is not linear.

### bilinear

    bilinear(product, X, Y)

Any product of jets that is linear in both factors, by the product rule.

### versor_map

    versor_map(V, X)

`V X̂ V⁻¹` (`V X V⁻¹` for an even V), where the versor, the multivector or both may be jets.

### outermorphism_of

    outermorphism_of(images, X)

The outermorphism that maps the basis vector i to `images[i]`, applied to X. The images, X or both may be jets, so this differentiates with
respect to the linear map as well. The images may belong to another algebra than X.

## src/calculus/operators.jl

Derivatives of functions of multivectors.

### differential

    differential(F, X, A)

`A ∗ ∂F(X)`, the derivative of F at X in the direction A. The function must work on `MultivectorJet`s, which any function written
with the functions and operators of multivectors does. This includes the operators of this module: the point can carry derivatives, so
`curl(y -> curl(f, y), x)` is an exact second derivative. For a function of several multivectors, X and A are tuples or vectors of the same length.

    differential(f, x, tangent)

The derivative of f at the vector, bivector, blade or similitude x along a tangent.

### value_and_differential

    value_and_differential(F, X, A)

`(F(X), A ∗ ∂F(X))` from one evaluation of F.

### higher_differential

    higher_differential(F, X, A, order)

`(A ∗ ∂)^order F(X)`, the derivative of the given order along one direction.

### mixed_differential

    mixed_differential(F, X, directions)

`A_1∗∂ A_2∗∂ … F(X)` for different directions.

### second_differential

    second_differential(F, X, A, B)

`F_AB(X) = B∗∂ A∗∂ F(X)`. It is symmetric in A and B.

    second_differential(f, x, a[, b]; step = nothing)

For an object x of a quadratic space: the second derivative of f along the curve through x with the rate a, or for two rates the symmetric second derivative in
a and b, as a `DifferenceResult`.

The curve is a straight line for vectors and bivectors, a uniform turn with an exponential weight for blades, and `exp(t(σ + W M)) S` for similitudes. The
function must return a number, a vector or a bivector. The first derivatives are exact, and the second one comes from differences of them. `step` is the largest
distance along the curve.

### basis_and_reciprocals

    basis_and_reciprocals(ga, n; grades = nothing, within = nothing, pairing = :metric)

The basis blades `a_J` of the space of a multivector variable, each with its reciprocal blade `a^J`, so that `a^J ∗ a_K` is 1 for J = K and 0
otherwise. `grades` restricts the variable to some grades, and `within` to the subspace of a blade.

### derivative

    derivative(F, X; grades = nothing, within = nothing, side = :left, n = nothing, pairing = :metric)

The multivector derivative `∂F(X) = Σ a^J (a_J ∗ ∂F)`.

The result depends on the space that X can vary in. By default this is the whole algebra. `grades = k` is the derivative by a k-vector, and
`within = I` keeps the variable in the subspace of the blade I. `side = :right` puts the reciprocal blades to the right of F, which is `Ḟ ∂̇`.

A degenerate metric has no reciprocal vectors, which is an error. `pairing = :euclidean` uses the reciprocal vectors of the Euclidean metric
instead. All products still use the metric of the algebra.

    derivative(jet, k = 1)

Derivative number k: the k-th derivative of a Taylor jet, or the derivative along direction k.

### vector_derivative

    vector_derivative(F, x; part = :full, within = nothing, n = nothing, pairing = :metric)

`∂F(x)` for a vector variable. `part` is `:full`, `:inner` for `∂·F` or `:outer` for `∂∧F`.

    vector_derivative(point, field; part = :full, covariant = false, of_coordinates = false)

`∂F = Σ x^i ∂_i F` for the tangent vectors x_i of a surface and their reciprocal vectors, at a `ManifoldPoint`. `covariant = true`
projects the result onto the tangent space, which gives the derivative ∇F of a field in the surface.

### gradient

    gradient(φ, x; …)

`∂φ(x)` of a function with real values and a vector variable. The options are those of `vector_derivative`.

For a vector, bivector, blade or similitude x of a quadratic space the result is a tangent, see `tangent`. `gradient(point, field)` is
the gradient on a surface.

    gradient(f, x; pairing = :metric)

For an object x of a quadratic space, or a tuple of objects: the gradient of a function with real values.

For a vector it is the vector derivative `∂φ`, and for a bivector the derivative `∂φ` by a bivector as in `derivative`. Both use the reciprocal
vectors of the metric, or those of the Euclidean metric with `pairing = :euclidean`. For a blade or a similitude it is the rate G for which the derivative
along every rate A is `inner_product(G, A)`. This inner product is Euclidean, so G is the direction of steepest ascent for each metric.

### divergence

    divergence(F, x; …)

`∂·F(x)`, by the left contraction. It lowers every grade by one. `divergence(point, field)` is the covariant divergence on a surface.

### curl

    curl(F, x; …)

`∂∧F(x)`. It raises every grade by one. `curl(point, field)` is the covariant curl on a surface.

### laplacian

    laplacian(F, x; within = nothing, n = nothing, pairing = :metric)

`∂²F(x)` for a vector variable. It keeps the grades of F.

    laplacian(point, field; of_coordinates = false)

`∇·∇F`, the Laplacian of the covariant derivative on a surface. For a function with real values this is the Laplace-Beltrami operator. The
multivectors of the field must belong to the surface.

### adjoint_derivative

    adjoint_derivative(F, X, B; grades = nothing, within = nothing, n = nothing, pairing = :metric)

The adjoint `F̄(B) = ∂F ∗ B` of the differential, for which `B ∗ F(A) = F̄(B) ∗ A`.

### simplicial_derivative

    simplicial_derivative(F, vectors; n = nothing, pairing = :metric)

`(1/r!) ∂_r ∧ … ∧ ∂_1 F(a_1, …, a_r)` of a function of r vectors.

For `F = L(a_1 ∧ … ∧ a_r)` with a linear L, this is the derivative of L by an r-vector. The cost grows as n^r.

### Jacobian

    Jacobian

The matrix of a differential. `matrix[i, j]` is the coefficient of `output_blades[i]` in the derivative along `input_blades[j]`. Blades are
lists of basis indices.

### jacobian

    jacobian(F, X; grades = nothing, output_grades = nothing, n = nothing)

The matrix of the differential in the basis blades, a `Jacobian`. It exists for every metric.

    jacobian(f, x)

The matrix of the derivative of a function of a vector, bivector, blade or similitude, in the coordinates of `rate_coordinates`.

    jacobian(f, x)

For an object x of a quadratic space: the matrix of the differential. Column j has the `rate_coordinates` of the derivative along the rate whose
coordinate j is 1 and whose other coordinates are 0.

## src/calculus/quadrature.jl

Quadrature rules for intervals, boxes, periodic coordinates and simplices.

### QuadratureRule

    QuadratureRule(nodes, weights)

Points and weights of an integral over a box `[0, 1]^m` or over the simplex `uᵢ ≥ 0, Σ uᵢ ≤ 1`. Each column of `nodes` is one point. All weights are
positive.

Create one with `gauss_legendre_rule`, `periodic_rule`, `simplex_rule` or `product_rule`.

### gauss_legendre_rule

    gauss_legendre_rule(count)

The rule of Gauss and Legendre on [0, 1]. It is exact for polynomials up to the degree `2count - 1`.

### periodic_rule

    periodic_rule(count)

Equal weights at equal distances, for a function whose period is the interval. It is exact for trigonometric polynomials up to the degree
`count - 1`, and it converges faster than any power for a smooth function.

### product_rule

    product_rule(rules)

The rule on the product of the domains. The first coordinate changes slowest.

### simplex_rule

    simplex_rule(dimension, count)

A rule on the simplex with `count^dimension` nodes, exact for polynomials up to the total degree `2count - dimension`. It is the Gauss rule of a box
that is mapped to the simplex, so the nodes are not symmetric in the corners.

## src/calculus/scalar_jet.jl

Real numbers that carry their derivatives.

### ScalarJet

    ScalarJet(truncation, coefficients)

An immutable number with its derivatives, stored as the coefficients of a truncated series. `value``(x)` is the number and
`derivative``(x, k)` its derivative k. The operators and the usual functions (`sin`, `exp`, `sqrt`, `atan(y, x)`, …) are
defined for jets. Comparisons use the value only.

Create one with `scalar_variable`, `scalar_from_rates` or `constant_jet`.

### constant_jet

    constant_jet(truncation, value)

A number or a multivector whose derivatives are zero.

### scalar_variable

`value + rate·t` up to the given order in t.

### scalar_from_rates

A number with its first derivatives along several directions.

### value

The value of a jet, without the derivatives.

### inner_derivative

    inner_derivative(jet, k = 1)

Derivative k of the inner series of a `product_truncation`, as a series in the outer variables.

## src/calculus/spaces/geodesics.jl

Geodesics between the subspaces of a space with a positive definite metric, with derivatives.

### tangent_bivector

    tangent_bivector(start, change)

The part of a change that turns the blade `start`, as a bivector that is tangent at `start`. `change` is a bivector. For the
`QuadraticSubspaceRate` of a blade, use `tangent_bivector(rate)`.

### geodesic_logarithm

    geodesic_logarithm(start, target)

The tangent bivector W at `start` for which `exp(W)` turns the span of `start` to the span of `target`.

The planes of W are the principal planes of the two subspaces, and their angles are the principal angles. The weights have no influence, but both blades
need the same orientation. It is an error at a right angle, where the shortest geodesic is not unique.

### geodesic_exponential

    geodesic_exponential(start, direction)

The blade `exp(W) A exp(-W)` at the end of the geodesic from A = `start`. W is the tangent part of `direction`.

### parallel_transport

    parallel_transport(start, direction, moved)

The tangent bivector `moved` after its parallel transport along the geodesic `geodesic_exponential(start, tW)` from t = 0 to t = 1.

## src/calculus/spaces/operators.jl

Derivatives of functions of vectors, bivectors, blades and similitudes of the quadratic spaces.

### SpaceVector

    SpaceVector(space, x)

A vector together with its space, for the operators that take derivatives by a vector.

### tangent

    tangent(x, rates)

The tangent of an object with a list of its rates, one for each direction.

The rates are vectors for a `SpaceVector`, bivectors or coefficient matrices for a bivector, `QuadraticSubspaceRate` for a blade, and
`QuadraticSimilitudeRate` for a similitude.

### rate_coordinates

    rate_coordinates(rate)

The independent numbers of a rate: the components of a vector, the coefficients of `e_i ∧ e_j` with i < j of a bivector, ρ and the matrix N in an orthonormal
basis of the orthogonal complement for a blade, or σ and `W[i, j]` with i < j for a similitude.

### rate_dimension

The number of independent coordinates of the rates of an object.

### rate_from_coordinates

    rate_from_coordinates(x, coordinates)

The rate of the object x with the given `rate_coordinates`.

### DifferenceResult

A derivative from differences: `value`, and `error`, an estimate of its absolute error.

### finite_difference

    finite_difference(f, x, rate; step = nothing)

The derivative of an ordinary function by finite differences, as a `DifferenceResult`.

Use it for a function that cannot work on tangents. f receives and returns the objects of the library, vectors or numbers. For a `SpaceVector` it receives
the vector. The result is less accurate than `differential`, about 9 to 11 digits for a smooth function, and it is wrong without a warning if f is not
smooth between the points.

## src/calculus/spaces/rates.jl

The derivatives of blades and similitudes in factored form.

### QuadraticSubspaceRate

    QuadraticSubspaceRate(blade, relative_weight_rate = 0, basis_rate = 0)

The derivative of a blade `w · q_1 ∧ … ∧ q_k` along a curve of blades. The field `relative_weight_rate` is ρ = w'/w, and `basis_rate` is an
n×k matrix N with `Qᵀ N = 0`. The derivative of the blade is `ρ w q_1 ∧ … ∧ q_k + w Σ_j q_1 ∧ … ∧ n_j ∧ … ∧ q_k`.

The part of the given `basis_rate` inside the span is a change of volume or of basis; the change of volume is added to ρ. Rates of the same
blade can be added and multiplied by numbers. `norm`, `inner_product`, `rate_coordinates`, `move` and `Multivector(rate)`
are defined.

### QuadraticSimilitudeRate

    QuadraticSimilitudeRate(similitude, relative_scale_rate = 0, bivector_rate = 0)

The derivative of a similitude `S = s·R` along a curve of similitudes: `S' = (σ + W M) S`. The field `relative_scale_rate` is σ = s'/s, and
`bivector_rate` the skew-symmetric coefficient matrix W of the angular velocity. M is the metric matrix.

Rates of the same similitude can be added and multiplied by numbers. `norm`, `inner_product`, `rate_coordinates`, `move` and
`similarity_matrix_rate` are defined.

### similarity_matrix_rate

The derivative of `get_similarity_matrix(S)` for a `QuadraticSimilitudeRate`.

### move

    move(rate, t)

The blade or the similitude after the time t on the standard curve with this rate: a uniform turn of the subspace with an exponential weight,
or `exp(t(σ + W M)) S`.

## src/calculus/spaces/sensitivity.jl

The sensitivity of the exponential and the logarithm of bivectors to errors of their arguments.

### exponential_adjoint

    exponential_adjoint(bivector, Y)

The adjoint derivative of the exponential. For each bivector rate C' (a skew-symmetric coefficient matrix) and each matrix Y the sum of the products of the
entries of Y and of the derivative of the matrix `exp(B)` along C' equals the sum for the result and C'. If Y is the gradient of a function by the entries
of `exp(B)`, the result is its gradient by the coefficient matrix of B.

### logarithm_adjoint

    logarithm_adjoint(similitude, Y)

The adjoint derivative of the logarithm. For each angular velocity W of the similitude and each skew-symmetric matrix Y the sum of the products of the entries
of Y and of the rate of `get_logarithm_bivector(S)` equals the sum for the result and W. It is an error at a half turn, where the logarithm jumps.

### exponential_condition

    exponential_condition(bivector)

An estimate of the relative condition number of `exp(bivector)`. It is a lower bound, in general within 1%.

### logarithm_condition

    logarithm_condition(similitude)

An estimate of the relative condition number of `get_logarithm_bivector(similitude)` for errors that keep the similitude an isometry times a number. It is a
lower bound, in general within 1%. It is infinite at a half turn, where the logarithm jumps, and at the identity, where the logarithm is zero.

## src/calculus/spaces/tangents.jl

Vectors, bivectors, blades and similitudes of the quadratic spaces together with their first derivatives.

### VectorTangent

    VectorTangent(space, x, rates)
    VectorTangent(space, components)

A vector of a quadratic space and its rates: a list of vectors, one for each direction, or an n×p matrix with a column for each direction. The
components can also be given as a list of `ScalarJet`. `x[i]` is the component i as a jet.

### BivectorTangent

    BivectorTangent(bivector, rates)

A bivector of a quadratic space and the rates of its coefficient matrix, a list with one matrix for each direction.

### SubspaceTangent

    SubspaceTangent(blade, weight_rates, basis_rates)
    SubspaceTangent(vectors, weight = 1)

A blade `w · q_1 ∧ … ∧ q_k` and its rates: the relative rates ρ of the weight, one for each direction, and the n×k matrices N with `Qᵀ N = 0`.
`QuadraticSubspaceRate` describes both. The second form is `weight · x_1 ∧ … ∧ x_k`, where at least one vector is a
`VectorTangent`.

### SimilitudeTangent

    SimilitudeTangent(similitude, scale_rates, bivector_rates)
    SimilitudeTangent(normals, scale = 1)

A similitude `S = s·R` and its rates: `S' = (σ + W M) S`, with the relative rates σ of the scale and the skew-symmetric matrices W, one for each
direction. `QuadraticSimilitudeRate` describes both. The second form is the product of the reflections with the given normals, at least one
of which is a `VectorTangent`.

### direction_count

The number of directions of a tangent.

### constant

    constant(x, like)

A constant object as a tangent. `like` is any tangent of the same calculation.

### cayley

The similitude with the matrix `(1 + L)⁻¹ (1 - L)` of `get_cayley_transform_rotor`.

### to_scalar

The number of a blade of grade 0.

## src/calculus/truncation.jl

The rules for multiplying truncated power series.

### Truncation

    Truncation

A truncation rule for the series of a jet, which stores a value and some of its derivatives as coefficients. It lists the
coefficients that exist and says which pairs of them contribute to each coefficient of a product:

- `taylor_truncation``(m)`: one direction, all orders up to m;
- `direction_truncation``(p)`: first derivatives along p directions, which share the computation of the value;
- `multilinear_truncation``(r)`: the mixed derivative along r different directions, such as the second differential;
- `product_truncation``(outer, inner)`: a series whose coefficients are series. A derivative of a function that contains a derivative
  needs it.

### taylor_truncation

Coefficients of 1, t, t², …, t^order.

### direction_truncation

Coefficients of 1, t_1, …, t_count, where every product t_i t_j is zero.

### multilinear_truncation

Coefficients of every product of different t_1, …, t_count, where t_i² = 0. The index of a coefficient is a bit mask plus 1.

### product_truncation

    product_truncation(outer, inner)

Series in the variables of `inner`, whose coefficients are series in the variables of `outer`. Coefficient `i * length(inner) + j`, counted from
zero, belongs to coefficient i of the outer and j of the inner series.
