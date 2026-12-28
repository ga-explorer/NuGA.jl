# NuGA.Outermorphisms: linear maps between spaces

Written by `docs/make_reference.jl` from the docstrings.

- [`src/outermorphisms/decompositions.jl`](#srcoutermorphismsdecompositionsjl)
- [`src/outermorphisms/derivation.jl`](#srcoutermorphismsderivationjl)
- [`src/outermorphisms/map_operations.jl`](#srcoutermorphismsmap_operationsjl)
- [`src/outermorphisms/operators.jl`](#srcoutermorphismsoperatorsjl)
- [`src/outermorphisms/outermorphism.jl`](#srcoutermorphismsoutermorphismjl)

## src/outermorphisms/decompositions.jl

Principal directions, stretches and rotations of a linear map between two spaces.

### OutermorphismSvd

    OutermorphismSvd

The singular value decomposition `f(vᵢ) = sᵢ uᵢ` of a map between two spaces with positive definite metrics, from
`singular_value_decomposition`.

The vectors vᵢ are orthonormal in the metric of the input space and the uᵢ in the one of the output space. The stretches sᵢ are in descending order. The
unit k-blades that grow most are the ones of the first k vectors, and their factor is `s₁ ⋯ sₖ`. Fields: `outermorphism`, `singular_values`,
`input_vectors` (the matrix with the columns vᵢ) and `output_vectors` (with the columns uᵢ).

### singular_value_decomposition

    singular_value_decomposition(f)

The principal directions and stretches, as an `OutermorphismSvd`. Both metrics must be positive definite. Also called `svd(f)`.

### condition_number

    condition_number(f, k = 1)

The largest factor for the volume of a k-blade divided by the smallest one. It is infinite if a k-blade maps to 0.

For `k = 1` these are the lengths of vectors, and `cond(f)` is the same number. For the grade of the whole space there is only one factor, so the number is 1.

### largest_gain

    largest_gain(d::OutermorphismSvd, k = 1)

The largest factor for the volume of a k-blade: a length for `k = 1`, an area for 2, and so on.

### smallest_gain

    smallest_gain(d::OutermorphismSvd, k = 1)

The smallest factor for the volume of a k-blade. It is 0 if a k-blade maps to 0.

### distance_to_isometry

    distance_to_isometry(f)

`sqrt(Σ log² sᵢ)` for the stretches sᵢ: the size of the logarithm of the stretch (the Hencky strain).

It is 0 for an isometry, and f and its inverse have the same distance. It is infinite if a vector maps to 0. Both metrics must be positive definite.

### input_subspace

    input_subspace(d::OutermorphismSvd, k)

The unit k-blade of the input space that grows most.

### output_subspace

    output_subspace(d::OutermorphismSvd, k)

The direction of the image of `input_subspace`, as a unit blade.

### low_rank_approximation

    low_rank_approximation(f, k)

The nearest map whose image has at most k dimensions. Both metrics must be positive definite.

### truncate

    truncate(d::OutermorphismSvd, k)

The nearest map whose image has at most k dimensions.

### pseudoinverse

    pseudoinverse(f, k = nothing)

The map that takes y to the shortest x for which `f(x)` is as near as possible to y. Also called `pinv(f)`.

Lengths are those of the two metrics, so a metric can hold the weights of measurements. With k, the result keeps only the k largest stretches, which
suppresses noise. The metrics must be positive definite, except for an invertible map, whose inverse this is.

### OutermorphismPolarDecomposition

    OutermorphismPolarDecomposition

The parts of a map `f = isometry ∘ stretch`, from `polar_decomposition`.

- `isometry`: the nearest map that keeps all inner products. If the output space is smaller, it keeps those of the vectors orthogonal to the kernel. It
  is a reflection or rotoreflection if the determinant is negative.
- `stretch`: the self-adjoint operator of the input space that acts first.
- `output_stretch``(p)`: the self-adjoint operator P of the output space with `f = P ∘ isometry`.

### output_stretch

    output_stretch(p::OutermorphismPolarDecomposition)

The self-adjoint operator P of the output space with `f = P ∘ isometry`.

### polar_decomposition

    polar_decomposition(f)

The parts `f = isometry ∘ stretch`, as a `OutermorphismPolarDecomposition`.

It exists for every map between spaces with positive definite metrics. For other metrics it needs an invertible map, and it need not exist: the function
raises an `ArgumentError` then.

## src/outermorphisms/derivation.jl

Generators of linear flows, extended to blades and multivectors.

### OuterDerivation

    OuterDerivation(space, D)

The extension `D(a ∧ b) = D(a) ∧ b + a ∧ D(b)` of a linear operator `x -> D x`.

It is the velocity of a flow: if vectors move by `x' = D x`, every blade, bivector and multivector X moves by `X' = D(X)`, and `exp(D, t)` is the
`Outermorphism` that moves them by the time t. Derivations can be added and multiplied by numbers. `D(x)` maps a vector, a bivector or a
multivector. The derivation of a blade is not a blade in general; see `rate_of`.

### from_bivector

    from_bivector(OuterDerivation, B)

The derivation `x -> B·x` of a bivector. Its flow is the rotation `exp(t B)`.

    from_bivector(Outermorphism, B)

The skew-adjoint operator `x -> B·x` of a bivector. `from_bivector(OuterDerivation, B)` generates the rotation of the bivector.

### to_outermorphism

    to_outermorphism(D::OuterDerivation)

The outermorphism of the same operator. It has the same effect on vectors but not on other objects.

### map_multivector

    map_multivector(D::OuterDerivation, X)

The derivation of a multivector of `GeometricAlgebra(base_space(D))`.

    map_multivector(f, X)

The image of a multivector of `GeometricAlgebra(input_space(f))` in the algebra of the output space.

### rate_of

    rate_of(D::OuterDerivation, blade)

A blade with its rate `D(B)`, as a `SubspaceTangent` with one direction. The derivation of a blade is not a blade in general, so the rate
consists of the relative rate of the weight and the motion of the basis.

### symmetric_part

    symmetric_part(D::OuterDerivation)

The self-adjoint part, which changes lengths and angles (the rate of strain). The metric must not be degenerate.

    symmetric_part(f)

The self-adjoint part `(f + f̄)/2`. The metric must not be degenerate.

### skew_bivector

    skew_bivector(D::OuterDerivation)

The bivector of the skew-adjoint part, which is the angular velocity. The metric must not be degenerate.

    skew_bivector(f)

The bivector B with `f(x) = S(x) + B·x` for the self-adjoint part S.

### generates_isometries

True if the flow keeps all inner products.

### compound_matrix

    compound_matrix(D::OuterDerivation, k)

The matrix of the derivation on k-vectors. The basis blades are in the order of ascending bit masks.

    compound_matrix(f::Outermorphism, k)

The matrix of the map on k-vectors. The basis blades are in the order of ascending bit masks.

## src/outermorphisms/map_operations.jl

Linear equations, means, orders, observers and time-dependent flows.

### solve

    solve(f::Outermorphism, y)

The vector x with `f(x) = y`, for an invertible map. y can also be a matrix of column vectors. Also called `f \ y`.

This is more accurate than `get_inverse`. See `solve_least_squares` for other maps.

### solve_least_squares

    solve_least_squares(f::Outermorphism, y)

The shortest x for which `f(x)` is as near as possible to y. y is a vector or a matrix of column vectors.

Lengths are those of the two metrics, as in `pseudoinverse`, so the output metric can hold the weights of measurements.

### get_order

    get_order(f::Outermorphism, max_order = 120)

The smallest `k > 0` with `f^k = 1`, or `nothing` if there is none up to `max_order`.

### is_finite_order

    is_finite_order(f::Outermorphism, max_order = 120)

True if the map returns to the identity after at most `max_order` steps. See `get_order`.

### conjugate_by

    conjugate_by(f::Outermorphism, g::Outermorphism)

The same map for another observer, `g * f * inv(g)` for an invertible map g from the space of f to the one of the observer.

### volume_preserving_part

    volume_preserving_part(f::Outermorphism)

The map `f / |det f|^(1/n)`, whose determinant is 1 or −1. In mechanics it is the isochoric part of a deformation.

### BoostAndRotation

    BoostAndRotation

The parts `f = boost * rotation` of an isometry of a Lorentzian space for one observer, from `boost_and_rotation`.

Fields: `observer` (the unit vector of the time axis), `boost`, `rotation` (which acts first), `rapidity` (the angle φ ≥ 0 of the boost), `velocity` (of the
image of the observer in units of the speed of light, orthogonal to the observer and with the length `tanh φ`) and `bivector` (its exponential is the boost).

### boost_and_rotation

    boost_and_rotation(f::Outermorphism, observer)

The parts `f = boost * rotation` for an observer in a Lorentzian space, as a `BoostAndRotation`.

`observer` is the vector of the time axis. The rotation keeps this vector, and the boost turns it into its image. f must be an isometry that does not
reverse the time direction.

### random_outermorphism

    random_outermorphism(rng, input, singular_values, output = input)

A random map with given stretches between spaces with positive definite metrics.

There is one number for each dimension of the smaller space. Two orthonormal frames are drawn, one for each space.

### mean_map

    mean_map(maps; weights = nothing, max_iterations = 200)

The map m with `Σ wᵢ log(m⁻¹ fᵢ) = 0`, for invertible maps between the same two spaces.

For rotations about one axis it has the mean angle, and for commuting stretches the geometric mean. If all maps are composed with a map on either side, so
is the mean. For similitudes it is a similitude. Raises an `ArgumentError` if the maps are too far apart for a mean, for example if their determinants have
different signs.

### magnus_exp

    magnus_exp(derivation, start, stop, steps = 1)
    magnus_exp(times, derivations)

The flow from the time `start` to `stop` of a derivation that depends on the time: the map Φ with `X(stop) = Φ(X(start))` for `X' = D(t)(X)`.

`derivation` is a function that returns an `OuterDerivation`. Each step uses the Magnus expansion of fourth order: D at two times and one commutator.
The error falls as `steps^-4`. If all D(t) generate isometries, the result is an isometry for any number of steps.

The second form takes the derivation at some increasing times. Between them it is a cubic polynomial through the four nearest ones, so the error falls with
the fourth power of their distance.

## src/outermorphisms/operators.jl

Functions of a map of a space to itself.

### is_projection

True if `f(f(x)) = f(x)`.

### is_orthogonal_projection

True for a projection along the directions that are orthogonal to its image.

### is_involution

True if `f(f(x)) = x`, as for every reflection.

### is_self_adjoint

True if `f(x)·y = x·f(y)`. This also has a meaning in a degenerate metric.

### is_skew_adjoint

True if `f(x)·y = -x·f(y)`, so that the map is `x -> B·x` for a bivector B.

### is_normal

True if the map commutes with its adjoint. The metric must not be degenerate.

### characteristic_coefficients

    characteristic_coefficients(f)

The traces of the map on the k-vectors for `k = 0, …, n`, which do not depend on the coordinates. The first ones are 1 and the trace, and the last
one is the determinant. They are the coefficients in `det(1 + t f) = Σ cₖ tᵏ`.

### skew_part

    skew_part(f)

The part `(f - f̄)/2`, which is `x -> B·x` for the bivector B of `skew_bivector`.

### fractional_power

    fractional_power(f, p)

The map `exp(p log f)`, also written `f^p`. The square root is the one for `p = 1/2`.

### interpolate

    interpolate(f, g, t)

The map `f exp(t log(f⁻¹ g))`, which is f at `t = 0` and g at `t = 1`. Both maps must be invertible. Raises an `ArgumentError` if `f⁻¹ g` has no real
logarithm, for example if the determinants have different signs.

### restrict

    restrict(f, input_blade = nothing, output_blade = nothing)

The map limited to a subspace, in coordinates of the subspace. The spaces of the result are the small spaces of `subspace_embedding`. With
`output_blade` the images are projected on this subspace, which must not be null. Nothing is lost if it contains them.

## src/outermorphisms/outermorphism.jl

The outermorphism of a linear map between two quadratic spaces.

### Outermorphism

    Outermorphism(input_space, output_space, A; inverse = nothing)
    Outermorphism(space, A; inverse = nothing)

The extension `f(a ∧ b) = f(a) ∧ f(b)` of the linear map `x -> A x` from the input space to the output space.

A is an m×n matrix, where m is the dimension of the output space and n the one of the input space. The object cannot be changed. `f(x)` maps a
vector, a matrix of column vectors, a `Subspace`, a `Bivector`, a multivector or a tangent, and `g ∘ f` or `g * f` is the map
"first f, then g". Other operators: `inv(f)`, `transpose(f)`, `f'` (the `adjoint` of the two metrics), and `f^k` for a map of a space to
itself.

A blade whose image has a smaller dimension maps to the zero blade. If A has full column rank, no blade maps to zero.

`inverse` is the matrix A⁻¹ if it is known. The factories give it for reflections, similitudes and similar maps, so that these count as
invertible however badly their matrix is scaled.

### input_space

The space of the vectors that a map takes.

### output_space

The space of the images of a map.

### map_matrix

    map_matrix(f)

The matrix A of a map `x -> A x`. Do not modify the result; `Matrix(f)` returns a copy.

### from_images

    from_images(Outermorphism, input_space, images, output_space = input_space)

The map that takes the basis vector i to `images[i]`, for a list of vectors.

### from_frames

    from_frames(Outermorphism, input_space, input_frame, output_frame, output_space = input_space)

The map that takes the columns of one matrix to those of another one, in the sense of least squares. If the input vectors do not span the
space, the directions orthogonal to them (Euclidean) map to 0.

### identity_outermorphism

    identity_outermorphism(space, output_space = space)

The identity, also between two types of spaces with the same metric matrix.

### scaling_outermorphism

    scaling_outermorphism(space, factor, output_space = space)

The map `x -> factor · x`. A blade of grade k is multiplied by `factor^k`.

### coordinate_selection

    coordinate_selection(input_space, indices, output_space)

The output coordinate i is the input coordinate `indices[i]`.

### coordinate_embedding

    coordinate_embedding(input_space, indices, output_space)

The input coordinate i becomes the output coordinate `indices[i]`. The other ones are 0.

### from_similitude

    from_similitude(Outermorphism, f, output_space = base_space(f))

The matrix `s·R` of a similitude as an outermorphism.

### subspace_embedding

    subspace_embedding(blade)

An isometry from a small `CanonicalQuadraticSpace` whose image is a given subspace.

The small space has the dimension and the signature of the subspace, and its pseudoscalar maps to a positive multiple of the blade. In a positive
definite subspace the matrix is `Q L⁻ᵀ` for the stored basis Q and the Cholesky factor L of `Qᵀ M Q`.

### hyperplane_reflection

    hyperplane_reflection(space, n, output_space = space)

The reflection `x - 2 (x·n)/(n·n) n` in the hyperplane with the normal n.

### hyperplane_projection

    hyperplane_projection(space, n, output_space = space)

The projection `x - (x·n)/(n·n) n` on the hyperplane with the normal n.

### subspace_projection

    subspace_projection(blade, output_space = base_space(blade))

The metric projection P on a subspace that is not null.

### subspace_rejection

    subspace_rejection(blade, output_space = base_space(blade))

The rejection `1 - P` from a subspace that is not null.

### subspace_reflection

    subspace_reflection(blade, output_space = base_space(blade))

The reflection `2 P - 1` in a subspace that is not null. It keeps the vectors of the subspace.

### change_of_coordinates

    change_of_coordinates(input_space, output_space)

An isometry between two spaces with the same signature, such as the canonical and the Witt layout of CGA. It goes through the canonical
coordinates of both spaces, so it agrees with the `SpaceConverter`.

### is_injective

True if only 0 maps to 0.

### is_surjective

True if the images fill the output space.

### is_invertible

True if the map has an inverse.

### kernel

    kernel(f)

The subspace of the input space that maps to 0, with weight 1. It is the scalar 1 if there is none.

### image

    image(f)

The subspace of all images, with weight 1. It is the scalar 1 for the zero map.

### get_similarity_factor

    get_similarity_factor(f)

The number `s > 0` for which `A / s` keeps all inner products, or `nothing`.

### is_automorphism

    is_automorphism(f)

True if the map is invertible and both spaces are the same, which means that their metric matrices are equal. This is an automorphism of the
vector space. `is_similitude` and `is_isometry` also test the inner products.

### is_similitude

True if there is a similitude with the same matrix, so that `to_similitude` works.

### is_orientation_preserving

True if the determinant is positive. The input and the output space need the same dimension.

### is_scaling

True if the map is `x -> c x` between spaces with the same metric matrix.

### is_identity

True if the map is `x -> x` between spaces with the same metric matrix.

### classify

    classify(f)

All properties of the map in one step, as a list of symbols, for example `[:injective, :isometry]`. The symbols are the names of the functions
`is_…`. The single tests share their results, so this costs little more than one of them.

### try_to_similitude

    try_to_similitude(f)

The similitude of the input space with the same matrix, or `nothing`. Both spaces need the same metric matrix, but not the same type.

### to_similitude

    to_similitude(f)

The similitude of the input space with the same matrix. Raises an `ArgumentError` if there is none.

### nearest_similitude

    nearest_similitude(f)

The similitude `s R` with the smallest error `Σ |f(eᵢ) - s R eᵢ|²` over an orthonormal basis. It is a reflection or rotoreflection if the
determinant is negative. Both spaces need the same positive definite metric.

### sign_and_log_determinant

    sign_and_log_determinant(f)

The sign of the determinant and the logarithm of its absolute value, which cannot overflow.

### adjugate

    adjugate(f)

The map with the matrix `adj(A)`, where `A adj(A) = det(A)`. It also exists for a singular map. Its transpose maps the coefficients of a
hyperplane, up to a factor, as `inverse_transpose` does.

### volume_factor

    volume_factor(f, blade = pseudoscalar(input_space(f)))

The factor of the metric volume in a subspace: a length for a vector, an area for a 2-blade, and so on. The subspace must not be null.

### map_hyperplane_normal

    map_hyperplane_normal(f, n)

The normal of the image of a hyperplane. See `inverse_adjoint`.

### map_dual_subspace

    map_dual_subspace(f, dual_blade)

The dual blade of the image of a subspace that is given by its dual blade (IPNS). See `inverse_adjoint`.

### pull_back

    pull_back(f, blade)

The subspace of all x whose image lies in a given subspace of the output space.

For a camera the result is the line of sight of an image point, or the plane of an image line. It contains the kernel of the map. As a blade it is
linear in the given one, and for a square matrix it is `det(A) f⁻¹(B)`. It is the zero blade if the image of the map and the subspace together do
not span the output space. No metric is used.

### inverse_transpose

    inverse_transpose(f)

The map with the matrix `A⁻ᵀ`, which maps the coefficients p of a hyperplane `pᵀ x = 0`. The vectors of PGA are such coefficients, so this is the
map of planes, lines and points in PGA if A maps homogeneous points.

### inverse_adjoint

    inverse_adjoint(f)

The map `f̄⁻¹`. If n is a normal of a hyperplane, then `f̄⁻¹(n)` is one of the image of the hyperplane, and dual (IPNS) blades map in the same way.
The metric of the output space must not be degenerate. For an isometry this is f itself.
