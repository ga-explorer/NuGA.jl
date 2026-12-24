# NuGA.Algebra: multivectors

Written by `docs/make_reference.jl` from the docstrings.

- [`src/algebra/basis.jl`](#srcalgebrabasisjl)
- [`src/algebra/basis_specs.jl`](#srcalgebrabasis_specsjl)
- [`src/algebra/bivectors.jl`](#srcalgebrabivectorsjl)
- [`src/algebra/conformal.jl`](#srcalgebraconformaljl)
- [`src/algebra/convert.jl`](#srcalgebraconvertjl)
- [`src/algebra/form.jl`](#srcalgebraformjl)
- [`src/algebra/frames.jl`](#srcalgebraframesjl)
- [`src/algebra/geometric_algebra.jl`](#srcalgebrageometric_algebrajl)
- [`src/algebra/maps.jl`](#srcalgebramapsjl)
- [`src/algebra/multivector.jl`](#srcalgebramultivectorjl)

## src/algebra/basis.jl

Basis blades and the sign rules of their products.

### Blade

The bit mask of a basis blade: bit `i − 1` is set if the blade contains the basis vector `e_i`.

### grade_of

The number of basis vectors in a basis blade.

### indices_of

The indices of the basis vectors in a basis blade, in ascending order.

### blade_of

    blade_of(indices) -> (sign, blade)

The wedge of basis vectors in the given order. The sign is 0 for a repeated index.

### swap_parity_mask

    swap_parity_mask(a)

`a>>1 ⊻ a>>2 ⊻ …`. Sorting the indices of `e_A e_B` takes an odd number of swaps exactly if this mask and B have an odd number
of bits in common.

### euclidean_gp_sign

Sign of `e_A e_B = ± e_{A Δ B}` if all basis vectors square to +1.

### op_sign

Sign of the wedge of two basis blades, 0 if they share a basis vector.

### reverse_sign

The factor `(−1)^(k(k−1)/2)` of the reverse of grade k.

### grade_involution_sign

The factor `(−1)^k` of the grade involution of grade k.

### clifford_conjugate_sign

The factor `(−1)^(k(k+1)/2)` of the Clifford conjugate of grade k.

### PRODUCTS

The names of the products of multivectors that are parts of the geometric product.

### blade_name

Text of a basis blade: `e124`, or `e(1,12)` with an index above 9.

## src/algebra/basis_specs.jl

Named bases: labels for LaTeX and text output, and the change between the basis of the metric and the display basis.

### cga_basis_matrices

    cga_basis_matrices(n) -> (forward, inverse)

The coordinate maps between the bases `(e₁, …, e_n, e₊, e₋)` and `(e_o, e₁, …, e_n, e_∞)`, with `e_o = ½(e₋ − e₊)` and
`e_∞ = e₋ + e₊`.

### QuadraticSpaceBasisSpecs

    QuadraticSpaceBasisSpecs

A canonical space with the names of its display basis; create one with `vga_specs` or `cga_specs`. The functions
`display_terms`, `to_text` and `to_latex` show numbers, blades and multivectors in the display basis.

### vga_specs

Euclidean space of n ≥ 2 dimensions with the labels 1, …, n.

### cga_specs

    cga_specs(n, orthogonal = false)

Conformal space of n ≥ 4 dimensions (n − 2 Euclidean ones), shown in the null basis `(e_o, …, e_∞)`, or in the basis `(…, e₊, e₋)` if
`orthogonal` is true.

### display_terms

    display_terms(specs, X, tolerance = 0)

The pairs `indices => coefficient` in the display basis, ordered by grade. X is a number, a blade of the space or a multivector of an
algebra with the same metric. Coefficients up to `tolerance` times the largest one are left out.

### to_latex

    to_latex(specs, X, tolerance = 0)

LaTeX text of X in the display basis; see `display_terms`.

### to_text

    to_text(specs, X, tolerance = 0)

Plain text of X in the display basis, such as `2 <1, 2>`; see `display_terms`.

## src/algebra/bivectors.jl

Numerical algorithms on bivectors of Euclidean algebras.

### BivectorPlane

A term `weight · u ∧ v` of a bivector, with orthonormal u and v and a positive weight.

### invariant_planes

    invariant_planes(B)

`B = Σ w_p u_p ∧ v_p` in mutually orthogonal planes, for the Euclidean metric. The planes commute, so `exp(B)` is the product of the
exponentials of the terms.

### clustering_index

    clustering_index(B)

The smallest distance between two eigenvalues `±i w` of the skew-symmetric matrix of a bivector. A small value means that the
invariant planes are not well determined.

### is_near_tridiagonal

    is_near_tridiagonal(B, tolerance = 1e-12)

True if B has only terms `eᵢ ∧ eᵢ₊₁`.

### tridiagonalize

    tridiagonalize(B) -> (T, Q)

An orthogonal matrix Q and a bivector T with only terms `eᵢ ∧ eᵢ₊₁`, such that the outermorphism of Q maps T to B.

### exp_bivector_4d

    exp_bivector_4d(B)

Closed form of `exp(B)` for a bivector of 4D Euclidean space, from its self-dual and anti-self-dual parts.

### align_bivectors_4d

    align_bivectors_4d(source, target)

Two simple rotors of 4D Euclidean space that together rotate one bivector onto another one. The bivectors must be congruent up to
their lengths. The self-dual and the anti-self-dual parts are aligned as 3D vectors, which stays accurate for nearly equal and
nearly opposite bivectors.

## src/algebra/conformal.jl

Conformal space on sparse multivectors.

### ConformalSpace

    ConformalSpace(n)

The conformal model of the n-dimensional Euclidean space on sparse multivectors. The metric is `e₁² = −1`, `e₂² = +1`, and the
Euclidean basis vectors are `e₃, e₄, …`. With the origin `o = (e₁ − e₂)/2` and infinity `∞ = e₁ + e₂`, `o · ∞ = −1`:

- the point `P = x + ½ x² ∞ + o` is a null vector with `P · Q = −½ |p − q|²`;
- the sphere `P − ½ ρ² ∞` and the hyperplane `n + δ ∞` are IPNS vectors: X lies on S if `X · S = 0`;
- wedges of points are OPNS blades: X lies on B if `X ∧ B = 0`.

Euclidean vectors are lists of coordinates; missing ones are zero. The module `NuGA.Geometry` has a conformal space with
many more operations.

### euclidean_blade

    euclidean_blade(space, x)

A Euclidean vector, or a multivector with its basis moved from `e₁, e₂, …` to `e₃, e₄, …`.

### point

    point(space, x)

`x + ½ x² ∞ + o`.

### sphere

    sphere(space, center, ρ²)

The IPNS sphere with a squared radius. A negative one gives an imaginary sphere.

### hyperplane

    hyperplane(space, normal, δ)

The IPNS hyperplane `n + δ ∞` of the points with `n · x = δ`.

### round_through

    round_through(space, points...)

The OPNS round `P₁ ∧ … ∧ P_k` through the points: a point pair, a circle, a sphere, … It is computed as `P₁ ∧ (P₂ − P₁) ∧ …` with
the differences of the coordinates taken before they are squared, which keeps the accuracy for points that are close to each other
and far from the origin.

### flat_through

    flat_through(space, points...)

The OPNS flat `P₁ ∧ … ∧ P_k ∧ ∞` through the points: a line, a plane, …

### flat

    flat(space, position, E)

The OPNS flat `P ∧ E ∧ ∞` through a point with the direction of the Euclidean blade E.

### direction

    direction(space, E)

The OPNS direction `E ∧ ∞`.

### to_opns

`X ⌋ I`: the OPNS blade of an IPNS blade.

### to_ipns

`X ⌋ I⁻¹`: the IPNS blade of an OPNS blade.

### weight

    weight(space, X)

`−∞ · X`, the coefficient of the origin in a vector.

### center

    center(space, S)

The position of a point or the centre of an IPNS sphere of any weight.

### squared_radius

    squared_radius(space, S)

ρ² of an IPNS sphere, negative for an imaginary one.

### radius

    radius(space, S)

`√|ρ²|` of an IPNS sphere.

### normal

    normal(space, H)

The normal n of an IPNS hyperplane `n + δ ∞`.

### distance_from_origin

    distance_from_origin(space, H)

The signed distance `δ / |n|` of an IPNS hyperplane from the origin.

### distance_squared

    distance_squared(space, P, Q)

`−2 P · Q` for points of any weight.

## src/algebra/convert.jl

Conversions between multivectors and the blades, bivectors and similitudes of the quadratic spaces.

### blade_from_columns

    blade_from_columns(ga, B, w = 1)

`w b₁ ∧ … ∧ b_k` for the columns of a matrix. The coefficients are the k × k minors of the matrix.

### blade_factors

    blade_factors(X, tolerance = 1e-10) -> (c, B)

`X = c b₁ ∧ … ∧ b_k` for the columns of the n × k matrix B, which has a k × k identity block in the rows of the largest coefficient c
and no entry above 1 in magnitude. Raises a `GeometryError` if X is not a blade to within the relative tolerance.

### from_subspace

    from_subspace(blade, ga = GeometricAlgebra(base_space(blade)))

The multivector of a `Subspace`.

### to_subspace

    to_subspace(X, space)

The `Subspace` of a blade in the same coordinates.

### from_bivector

    from_bivector(b, ga = GeometricAlgebra(base_space(b)))

The multivector of a `Bivector`.

    from_bivector(Rotor, B)

`exp(B/2)`: the isometry generated by B, the same map as `exp(b)` for a `Bivector` b of a space.

### to_bivector

    to_bivector(X, space)

The `Bivector` of a multivector of grade 2 in the same coordinates.

### from_similitude

    from_similitude(f, ga = GeometricAlgebra(base_space(f)))

The versor `n₁ n₂ …` of the reflection normals of a `Similitude`. A versor has no scaling factor, so it is left out; see
`ScalingRotor` for rotors with a scaling.

### to_similitude

    to_similitude(V, space, scale = 1)

The `Similitude` `x -> scale · V x̂ V⁻¹` of a versor.

## src/algebra/form.jl

Symmetric bilinear forms on ℝⁿ, the metric of a geometric algebra of fixed dimension.

### Signature

Counts of the positive, negative and zero eigenvalues of a metric.

### QuadraticForm

    QuadraticForm(M, tolerances = nothing)

A real vector space with the symmetric bilinear form `B(u, v) = uᵀ M v`. Any symmetric matrix is allowed: definite,
indefinite, degenerate or not diagonal. The spaces of NuGA offer much more for blades and isometries; a form only holds
what the multivectors need.

The constructors of the named metrics take the type first: `euclidean(QuadraticForm, 3)`,
`from_signature(QuadraticForm, 3, 1, 0)`, `minkowski(QuadraticForm, 4)`.

### diagonal_form

A form with the metric `diag(d)`.

## src/algebra/frames.jl

Frames of vectors, and the subspace of a blade.

### VectorFrame

    VectorFrame(vectors)
    VectorFrame(ga, M)

An ordered list of vectors, or of the columns of a matrix. A frame has a length, can be indexed and iterated.

### basis_frame

    basis_frame(ga, n = nothing)

The `VectorFrame` of the first n basis vectors.

### to_matrix

    to_matrix(frame, n = nothing)

The vectors of a frame as the columns of a matrix.

    to_matrix(f, n = nothing)

The n × n matrix of a map on vectors: the column i is the image of `e_i`. n is needed for an unbounded algebra. `Matrix(f)` is
the same as `to_matrix(f)`.

### get_metric_gram_matrix

    get_metric_gram_matrix(frame)

The inner products of the vectors in the metric of the algebra.

### euclidean_angles

The matrix of the Euclidean angles between the vectors of a frame.

### is_orthonormal

    is_orthonormal(frame, tolerance = 1e-10)

True if the vectors are orthogonal and square to ±1 in the metric.

### get_blade

The outer product of the vectors of a frame; zero if they are dependent.

### get_reciprocal_frame

    get_reciprocal_frame(frame)

The vectors `fⁱ` in the span of the frame with `fⁱ · f_j = δᵢⱼ`.

### rotors_to

    rotors_to(frame, target)

The rotors that take an orthonormal frame to another one, vector by vector; see `from_frames`.

### has_same_handedness

True if the outer products of two frames of the whole space have the same orientation.

### to_outermorphism

The `Outermorphism` that takes `e_i` to the i-th vector of a frame.

### GramSchmidtFrame

    GramSchmidtFrame(frame)

The Euclidean orthonormal frame `unit_directions` of a list of vectors, by a QR factorization with a positive diagonal.
`direction_norms[i]` is the length of the part of the vector i that is orthogonal to the vectors before it. If the vectors are the
derivatives of a curve, the ratios of consecutive norms are the `curvatures` of the curve.

### gram_schmidt

The `GramSchmidtFrame` of a frame.

### directions

The orthogonal vectors of a `GramSchmidtFrame`, with their lengths.

### curvatures

The ratios `|d_{i+1}| / |d_i|` of the lengths of a `GramSchmidtFrame`.

### darboux_blades

The blades `κᵢ uᵢ ∧ uᵢ₊₁` of a `GramSchmidtFrame`.

### darboux_bivector

The sum of the `darboux_blades`.

### BladeSubspace

    BladeSubspace(A)

The subspace of a blade A that is not null, with the operations of the metric of the algebra: `project`,
`reject`, `reflect`, `versor_product`, `complement` and `contains`.

### project

    project(subspace, X)

`(X ⌋ A⁻¹) ⌋ A`.

### reject

    reject(subspace, X)

`X − project(subspace, X)`.

### reflect

    reflect(subspace, X)

`(−1)^(x(a+1)) A X A⁻¹` for each grade x: the reflection in the subspace, which keeps its vectors.

### versor_product

    versor_product(subspace, X)

`A X̂ A⁻¹`.

### complement

    complement(subspace, X)

`X ⌋ A`.

## src/algebra/geometric_algebra.jl

The geometric algebra object: a metric plus factories for its elements.

### GeometricAlgebra

    GeometricAlgebra(q = 0, r = 0)
    GeometricAlgebra(form)
    GeometricAlgebra(space)
    GeometricAlgebra(M)

A geometric (Clifford) algebra with sparse multivectors. There are two kinds:

- `GeometricAlgebra(q, r)` has an unbounded number of basis vectors, as in the C# library (up to the 128 bits of a basis
  blade): the first q square to −1, the next r to 0, and all others to +1. The cost depends only on the stored terms.
- The other forms have a fixed dimension and any symmetric metric, from a `QuadraticForm`, a space of NuGA or a matrix.
  The basis need not be orthogonal.

Named metrics: `euclidean(GeometricAlgebra)`, `euclidean(GeometricAlgebra, n)`, `from_signature(GeometricAlgebra, p, q, r)`,
`projective` and `conformal`.

### projective

The unbounded algebra with `e₁² = 0` and all other squares +1.

### conformal

The unbounded algebra with `e₁² = −1` and all other squares +1; see `ConformalSpace`.

### as_algebra

    as_algebra(x)

The algebra of a `GeometricAlgebra` (itself), a `QuadraticForm` or a space.

### form

The bilinear form of an algebra of fixed dimension.

### dimension

The number of basis vectors, or `nothing` if it is unbounded.

### is_orthogonal

True if the metric is diagonal in the basis.

### basis_count

    basis_count(ga, n)

The checked number of basis vectors: n, or the dimension of the algebra if n is `nothing`.

### square

The square of the basis vector `e_i`.

### metric_matrix

    metric_matrix(ga, n = nothing)

The metric of the first n basis vectors.

## src/algebra/maps.jl

Linear maps on multivectors: outermorphisms, versors, rotors, reflectors and projectors.

### AbstractLinearMap

    AbstractLinearMap

A linear map on multivectors. `f(X)` is the image of a multivector, `to_matrix``(f, n)` the matrix of the map on
vectors, and `f ∘ g` the composition "first g, then f". Types: `LinearMap`, `Outermorphism`,
`MapSequence`, `Versor`, `ScalingRotor`, `Rotor`, `Reflector` and `Projector`.

### LinearMap

    LinearMap(ga, image)

The linear map with the image `image(indices)` for each basis blade, given by its list of basis indices. The images are computed
on first use and kept.

### from_images

    from_images(LinearMap, ga, images)

The map with the images of basis blades stored in a dictionary `indices => multivector`. All other blades map to 0.

### diagonal_map

    diagonal_map(ga, factor)

The map that multiplies every basis blade by `factor(indices)`.

### identity_map

The identity map of an algebra.

### map_vector

    map_vector(f, x)

The image of a vector given and returned as a list of coordinates.

### to_multivector_matrix

    to_multivector_matrix(f, n = nothing)

The `2ⁿ × 2ⁿ` matrix of the map on the arrays of `to_array`.

### is_grade_preserving

    is_grade_preserving(f, n = nothing, tolerance = 1e-10)

True if the image of every basis blade has the grade of the blade.

### Outermorphism

    Outermorphism(ga, M)
    Outermorphism(ga, image)

The extension `f(a ∧ b) = f(a) ∧ f(b)` of a linear map on vectors. The map is a matrix whose columns are the images of the basis
vectors, or a function from the index of a basis vector to its image.

### determinant

    determinant(f, n = nothing)

The factor in `f(I) = det(f) I` of the pseudoscalar of the first n basis vectors.

### compound_matrix

    compound_matrix(f, k, n = nothing)

The matrix of the map on k-vectors, with the basis blades in the order of their bit masks.

### MapSequence

    MapSequence(maps)

Maps applied one after the other; the first map in the list acts first. A sequence has a length, can be indexed and iterated.

### intermediate

    intermediate(sequence, X)

X and its image after each map of the sequence.

### to_versor

    to_versor(sequence)

The single versor of a sequence of versors or rotors.

### AbstractVersor

Versors, scaling rotors and rotors: maps `X -> ± V X W` given by a multivector V.

### AbstractScalingRotor

`ScalingRotor` and `Rotor`: the maps `X -> S X ~S`.

### Versor

    Versor(V)

A product V of invertible vectors with the twisted action `X -> V X̂ V⁻¹`. A vector v gives `−v X v⁻¹` for a vector X, the
reflection in the hyperplane orthogonal to v. See also `from_vectors` and `from_matrix`.

### ScalingRotor

    ScalingRotor(S)

An even versor S with the action `X -> S X ~S`: a rotation times the scaling factor `S ~S`.

### Rotor

    Rotor(R)

An even versor with `R ~R = 1` and the action `X -> R X ~R`. The factories that take vectors or angles use Euclidean lengths and
angles: `from_angle`, `givens`, `from_two_vectors` and `from_frames`. The factory
`from_bivector` uses the metric of the algebra.

### get_multivector

The multivector of a versor, a rotor or a reflector.

### is_valid

    is_valid(f, tolerance = 1e-10)

True if the multivector of a versor or a rotor has the defining property of its type.

### from_vectors

    from_vectors(Versor, vectors)

The versor `v₁ v₂ … v_k`. The reflection of the last vector acts first.

### from_matrix

    from_matrix(Versor, ga, M)

A versor, or a `Rotor` if there is one, of an isometry given by its matrix. The basis of the algebra must be
orthonormal (squares 1, −1 or 0).

### identity_rotor

The rotor 1 of an algebra.

### from_angle

    from_angle(Rotor, θ, plane)

`cos(θ/2) + sin(θ/2) P` with the 2-blade `plane` scaled to a unit blade P. For `P = v ∧ u` the rotor turns u towards v by θ.

### givens

    givens(Rotor, ga, i, j, θ)

`cos(θ/2) + sin(θ/2) eᵢ eⱼ`, which maps `eᵢ` to `cos θ eᵢ − sin θ eⱼ`.

### from_two_vectors

    from_two_vectors(Rotor, source, target, fixed...)
    from_two_vectors(ScalingRotor, source, target, factor = nothing)

The rotation of the direction of `source` to that of `target` in their plane. The plane of opposite vectors is not determined.
Its normal is then chosen orthogonal to `source` and to the vectors `fixed`, which must be orthonormal and orthogonal to `source`.

The scaling factor of a `ScalingRotor` is by default `|target| / |source|`, so that `source` maps to `target`.

### from_frames

    from_frames(Rotor, source, target)

A `MapSequence` of one rotor for each vector that together take an orthonormal frame to another one.

### angle_and_plane

    angle_and_plane(R) -> (θ, P)

The angle in [0, 2π] and the unit 2-blade P of a simple rotor `cos(θ/2) + sin(θ/2) P`.

### scaling_factor

The scaling factor `S ~S` of a rotor.

### with_scaling_factor

The `ScalingRotor` `√f R` of a rotor R.

### to_rotor

The `Rotor` of a scaling rotor, without the scaling.

### Reflector

    Reflector(v)

`X -> v X v⁻¹`, the reflection in the line of the vector v. `Versor(v)` has the opposite sign for vectors: it reflects in the
hyperplane orthogonal to v.

### Projector

    Projector(A)

The orthogonal projection `X -> (X ⌋ A⁻¹) ⌋ A` on a blade A that is not null.

### euclidean_unit_normal

    euclidean_unit_normal(vectors)

A unit vector orthogonal to the given orthonormal vectors, in the Euclidean metric.

### rotation_half_angle_and_plane

    rotation_half_angle_and_plane(source, target, fixed...) -> (cos θ/2, sin θ/2, P)

The rotation of the direction of `source` to that of `target`; see `from_two_vectors`. The angle comes from the
two-argument arctangent, so it is accurate for nearly parallel and nearly opposite vectors.

### householder_qr

    householder_qr(f, n = nothing) -> (Q, R)

`f = Q ∘ R` with a versor Q of Euclidean reflections and an outermorphism R of an upper triangular matrix with a diagonal ≥ 0.
Q is `nothing` if no reflection is needed.

## src/algebra/multivector.jl

Sparse multivectors.

### Multivector

    Multivector

An immutable element of a `GeometricAlgebra`: the basis blades with a non-zero coefficient, sorted by their bit masks.
Create one with `multivector`, `scalar`, `vector`, `blade_term`, `bivector` or
`pseudoscalar`.

| Operator | Meaning | Function |
|:---------|:--------|:---------|
| `X * Y` | geometric product | `gp` |
| `X ∧ Y` | outer product | `op` |
| `X \| Y` | left contraction | `lcp` |
| `~X` | reverse | `reverse(X)` |
| `X ^ n` | integer power, also negative | |
| `X[1, 3]` | coefficient of `e₁ ∧ e₃`; `X[]` is the scalar part | |

`+`, `-`, `*` and `/` also take real numbers. `exp`, `sin`, `cos`, `sinh`, `cosh`, `inv`, `norm`, `normalize`, `==` and `≈` are
defined. Iteration gives `(indices, coefficient)` pairs by grade.

### multivector

    multivector(ga, terms)

A multivector from pairs `indices => coefficient` such as `[[1, 2] => 3.0, [] => 1.0]` (a list or a `Dict`), or from an array of
all `2ⁿ` coefficients. In the array, the blade with the bit mask b is at the position `b + 1`: 1, e1, e2, e12, e3, …
An integer key is a bit mask. `ga` can also be a form or a space.

### zero_multivector

The multivector 0 of an algebra.

### vector

    vector(ga, x₁, x₂, …)
    vector(ga, x)

The vector with the given coordinates; missing ones are zero.

### vectors

The columns of a matrix as a list of vectors.

### blade_term

    blade_term(ga, indices, x = 1)

`x e_{i₁} ∧ e_{i₂} ∧ …` for basis vectors in the given order. An integer stands for one basis vector.

### bivector

    bivector(ga, C)

`Σ_{i<j} C[i, j] eᵢ ∧ eⱼ` for a skew-symmetric matrix C.

### pseudoscalar

    pseudoscalar(ga, n = nothing)

`e₁ ∧ … ∧ e_n`; n is needed for an algebra without a fixed dimension.

### pseudoscalar_inverse

The inverse of the pseudoscalar. It does not exist for a degenerate metric.

### outer_product

The outer product of a list of multivectors, 1 for an empty list.

### geometric_product

The geometric product of a list of multivectors, 1 for an empty list.

### random_vector

    random_vector(ga, [rng,] n = nothing)

A vector with coordinates that are uniform on [−1, 1).

### random_k_vector

    random_k_vector(ga, [rng,] k, n = nothing)

All coefficients of grade k uniform on [−1, 1). This is not a blade in general.

### random_blade

    random_blade(ga, [rng,] k, n = nothing)

The outer product of k random vectors.

### random_multivector

    random_multivector(ga, [rng,] n = nothing)

All coefficients of all grades uniform on [−1, 1).

### algebra

The `GeometricAlgebra` of a multivector or a map.

### terms

The stored terms as pairs of a bit mask and a coefficient, sorted by the mask.

### span_dimension

The largest index of a basis vector in use.

### scalar_part

The coefficient of grade 0.

### grades

    grades(X, tolerance = 0)

The grades that have a coefficient above the tolerance in magnitude, in ascending order.

### is_k_vector

    is_k_vector(X, k = nothing)

True if all terms have the same grade, or the grade k. Zero has every grade.

### is_even

True if all grades are even.

### is_odd

True if all grades are odd.

### to_array

    to_array(X, n = nothing)

All `2ⁿ` coefficients, with the blade of the bit mask b at the position `b + 1`.

### to_vector

    to_vector(X, n = nothing)

The coordinates of the grade-1 part.

### to_skew_matrix

    to_skew_matrix(X, n = nothing)

The skew-symmetric matrix C of the grade-2 part `Σ_{i<j} C[i, j] eᵢ ∧ eⱼ`, as in `coefficients_matrix`.

### in_algebra

    in_algebra(X, ga)

The same coefficients on the basis blades of another algebra.

### grade

    grade(X, k)

The part of grade k.

### part

    part(X, predicate)

The terms for which `predicate(indices, coefficient)` is true.

### even_part

The terms of even grade.

### odd_part

The terms of odd grade.

### drop_small_terms

The terms with a coefficient above an absolute tolerance.

### map_coefficients

    map_coefficients(f, X)

Every stored coefficient c replaced by `f(c)`.

### grade_involution

Grade k multiplied by `(−1)^k`.

### clifford_conjugate

Grade k multiplied by `(−1)^(k(k+1)/2)`.

### norm_squared

    norm_squared(X)

The scalar part of `X ~X` in the metric. It can be negative, or zero for an X that is not zero.

### enorm_squared

The sum of the squared coefficients, whatever the metric.

### enorm

The Euclidean norm of the coefficients.

### enormalized

The multivector divided by its `enorm`.

### fdp

    fdp(X, Y)

Fat-dot product `Σ ⟨X_r Y_s⟩_{|r−s|}`.

### gp

Same function as above.

### hip

Same function as above.

### lcp

Same function as above.

### op

Same function as above.

### rcp

Same function as above.

### efdp

    efdp(X, Y)

The product `fdp` with all basis vectors orthonormal, whatever the metric of the algebra.

### egp

Same function as above.

### ehip

Same function as above.

### elcp

Same function as above.

### ercp

Same function as above.

### sp

Scalar product `X ∗ Y = ⟨X Y⟩₀`, a number.

### esp

The scalar product `sp` with all basis vectors orthonormal.

### cp

Commutator product `(X Y − Y X) / 2`.

### acp

Anticommutator product `(X Y + Y X) / 2`.

### ecp

The commutator product `cp` with all basis vectors orthonormal.

### eacp

The anticommutator product `acp` with all basis vectors orthonormal.

### scalar_product

The long name of `sp`.

### anti_commutator

The long name of `acp`.

### versor_inverse

    versor_inverse(X)

`~X / (X ~X)` for a versor or a blade. Only the scalar part of `X ~X` is looked at.

### hermitian_inverse

    hermitian_inverse(X)

`~X / |X|²` with the Euclidean norm of the coefficients. For a versor or a blade of a Euclidean metric this is the inverse. In
other metrics it is a pseudo-inverse that exists for every X except zero.

### inverse_by_matrix

    inverse_by_matrix(X)

The inverse of any invertible multivector, from the linear system `X Y = 1`. Only the basis vectors in use enter the system, up
to 12 of them.

### dual

    dual(X, n = nothing)

`X ⌋ I⁻¹` with the pseudoscalar I of the first n basis vectors. It does not exist for a degenerate metric.

### undual

    undual(X, n = nothing)

`X ⌋ I`, the inverse of `dual`.

### edual

The `dual` with all basis vectors orthonormal. It exists for every metric.

### eundual

The inverse of `edual`.

### exp_by_taylor

    exp_by_taylor(X, tolerance = eps())

The exponential as `exp(X/2ˢ)^(2ˢ)` with `|X/2ˢ| ≤ 1/2`.

### left_product_matrix

    left_product_matrix(X, product = gp, n = nothing)

The matrix of `Y -> product(X, Y)` on the arrays of `to_array`, where `product` is a function such as `gp`,
`op`, `lcp` or `egp`.

### right_product_matrix

    right_product_matrix(X, product = gp, n = nothing)

The matrix of `Y -> product(Y, X)`; see `left_product_matrix`.

### is_near_zero

    is_near_zero(X, tolerance = 1e-12)

True if no coefficient is larger than the tolerance in magnitude.

### is_blade

    is_blade(X, tolerance = 1e-10)

True if X is the outer product of vectors.

### is_versor

    is_versor(X, tolerance = 1e-10)

True if X is even or odd, `X ~X` is a scalar other than zero, and X maps vectors to vectors.

### to_ga_latex

    to_ga_latex(X, subscripts = string.(1:128))

LaTeX text such as `2 + 3 \boldsymbol{e}_{1,3}`, with a name for each basis vector.
