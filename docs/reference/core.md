# Core: spaces, blades, bivectors, similitudes

Written by `docs/make_reference.jl` from the docstrings.

- [`src/bivectors/bivector.jl`](#srcbivectorsbivectorjl)
- [`src/bivectors/planes.jl`](#srcbivectorsplanesjl)
- [`src/converters/converters.jl`](#srcconvertersconvertersjl)
- [`src/similitudes/similitude.jl`](#srcsimilitudessimilitudejl)
- [`src/spaces/canonical.jl`](#srcspacescanonicaljl)
- [`src/spaces/euclidean.jl`](#srcspaceseuclideanjl)
- [`src/spaces/factories.jl`](#srcspacesfactoriesjl)
- [`src/spaces/frames.jl`](#srcspacesframesjl)
- [`src/spaces/interface.jl`](#srcspacesinterfacejl)
- [`src/spaces/spectra.jl`](#srcspacesspectrajl)
- [`src/spaces/sylvester.jl`](#srcspacessylvesterjl)
- [`src/spaces/witt.jl`](#srcspaceswittjl)
- [`src/subspaces/analysis.jl`](#srcsubspacesanalysisjl)
- [`src/subspaces/products.jl`](#srcsubspacesproductsjl)
- [`src/subspaces/subspace.jl`](#srcsubspacessubspacejl)
- [`src/subspaces/text.jl`](#srcsubspacestextjl)
- [`src/tolerances.jl`](#srctolerancesjl)

## src/bivectors/bivector.jl

Bivectors: elements of the Lie algebra of the isometries of a metric.

### Bivector

    Bivector{S}

A bivector `B = Σ_{i<j} C_ij e_i ∧ e_j` of a space of type `S`, stored as the exactly skew-symmetric matrix C
(`coefficients_matrix`). Its `generator_matrix` `L = C M` generates the isometries `exp(t L)`.

Create it with `bivector` and related factories. Operators: `+`, `-`, multiplication and division by numbers.
Aliases: `GrassmannBivector`, `EuclideanBivector`, `CanonicalBivector`, `SylvesterBivector`, `WittBivector`.

### bivector

    bivector(space, C)

The bivector with the skew-symmetric coefficient matrix C.

### bivector_from_coefficients_matrix

Same function as above.

### coefficients_matrix

    coefficients_matrix(bivector)

The skew matrix C of `B = Σ_{i<j} C_ij e_i ∧ e_j`. Do not modify the result.

### generator_matrix

    generator_matrix(bivector)

The metric-skew matrix `L = C M`. Do not modify the result; `get_isometry_generator_matrix` returns a copy.

### get_isometry_generator_matrix

Copy of the `generator_matrix`.

### get_2form_matrix

Matrix `M C M` of the 2-form `(u, v) ↦ uᵀ M C M v`, exactly skew-symmetric.

### enumerate_indexed

List of `(i, j, C_ij)` for `i < j`.

### inner_product

    inner_product(a::Bivector, b::Bivector)

`−½ tr(L_A L_B)`. For blades it is the determinant of the cross Gram matrix times the weights.

    inner_product(space, u, v)

`uᵀ M v`. For an indefinite canonical metric the sum is compensated, because its terms can cancel.

    inner_product(a, b)

Scalar product of two blades: the grade-0 part of the geometric product `A B`, that is,
`(-1)^{k(k-1)/2} w_A w_B det(Q_Aᵀ M Q_B)`. It is 0 for different grades. Also written `A ⋅ B`.

### quad_blade_norm_squared

    quad_blade_norm_squared(bivector)

`2 |B|⁴ − tr(L⁴)`. It is zero if the bivector is a single blade, and for a Euclidean metric only then.

### metric_distance_to

    metric_distance_to(a, b)

`magnitude` of the difference of two bivectors.

### euclidean_distance_to

    euclidean_distance_to(a, b)

Euclidean norm of the difference of the coordinates of two bivectors. Alias: `get_distance_to`.

### get_distance_to

Same function as above.

### determinant

    determinant(bivector) -> DeterminantData

Determinant of the coefficient matrix.

### pfaffian

    pfaffian(bivector) -> DeterminantData

Pfaffian of the coefficient matrix, whose square is the determinant. It is 0 in odd dimensions. `value` gives the number.

### pfaffian_value

The `pfaffian` as a `Float64`.

### is_simple_blade

    is_simple_blade(bivector)

True if the bivector is a single blade `u ∧ v`. A fast test of `C³ = −½ ‖C‖² C` on a few fixed vectors.

### is_simple_blade_deterministic

    is_simple_blade_deterministic(bivector, tolerance = tolerances(bivector).zero)

As `is_simple_blade`, from the singular values of C.

### exp_as_matrix

    exp_as_matrix(bivector)

Matrix of the isometry `exp(L)`.

### get_cayley_transform_rotor

    get_cayley_transform_rotor(bivector)

The isometry `(I + L)⁻¹ (I − L)`.

### apply_exponential

    apply_exponential(bivector, t, v)

`exp(t L) v`, by Taylor steps for generators of moderate size.

### apply_exponential_via_taylor

`exp(L) v`. See `apply_exponential`.

### apply_exponential_via_krylov

    apply_exponential_via_krylov(bivector, v, t, m)

Approximation of `exp(t L) v` in a Krylov space of at most m dimensions (Arnoldi process). Exact for `m = n`.

### apply_exponential_closed_form

    apply_exponential_closed_form(bivector, t, v)

`exp(t L) v` from the invariant planes of L. Only for the Euclidean metric.

### adjoint_action

    commutator(a, b)

The bivector with the generator `L_A L_B − L_B L_A`. Alias: `adjoint_action`.

### commutator

Same function as above.

### killing_form

    killing_form(a, b)

`(n − 2) tr(L_A L_B)`, the Killing form of the Lie algebra so(p, q).

### bch_combinator

    bch_combinator(a, b)

Baker–Campbell–Hausdorff series up to fourth order for the bivector Z with `exp(Z) ≈ exp(A) exp(B)`.

### slerp

    slerp(a::Bivector, b::Bivector, t)

Logarithm of the point at t on the geodesic from `exp(A)` to `exp(B)`, or the value of the series
`bch_combinator` if one of the logarithms does not exist or the metric is degenerate.

    slerp(a, b, t)

Point on the shortest path from a to b, for t in [0, 1]. The frame of a blade follows the geodesic of the Grassmann manifold,
and the size of the weight changes geometrically.

### apply_matrix

`L v`

### left_contraction_with_vector

`v ⌋ B = −L v`

### right_contraction_with_vector

`B ⌊ v = L v`

### rejection_of_vector

`v − project_vector(bivector, v)`

### solve_support

    solve_support(bivector, y)

The x in the support (the range of L) with `L x = y`, for y in the support.

## src/bivectors/planes.jl

Decomposition of a bivector into commuting blades, B = Σ w_i u_i ∧ v_i.

### canonical_plane_list

    canonical_plane_list(bivector) -> Vector{Tuple{Vector, Vector, Float64}}

Triples `(u, v, w)` with `B = Σ w u ∧ v`, where u and v are orthonormal in the Euclidean sense. The blades commute, so the
isometry `exp(B)` is the product of the isometries of the planes. For some bivectors of an indefinite or degenerate metric no
such decomposition exists; then the terms still add up to B, and a warning is logged.

### decompose_to_blades

    decompose_to_blades(bivector)

The commuting blades of `canonical_plane_list` as `Subspace`s. Aliases: `get_invariant_subspaces` and
`get_commuting_subspaces`.

### get_commuting_subspaces

Same function as above.

### get_invariant_subspaces

Same function as above.

### get_canonical_subspaces

    get_canonical_subspaces(bivector)

One blade `C_ij e_i ∧ e_j` for each coefficient that is not negligible.

## src/converters/converters.jl

Conversion of vectors, matrices and geometric objects between spaces that are related by a linear map.

### BilinearSpaceConverter

    SpaceConverter(source, target, A)

Linear change of coordinates `y = A x` between two spaces. `to_target` and `to_source` convert vectors, matrices
of column vectors, blades, bivectors and similitudes. The field `is_isometry` tells whether A preserves the metric; if not, only
vectors and blades have a meaningful image.

See also `symmetric_to_inertia`, `symmetric_to_diagonal`, `symmetric_to_euclidean` and
`witt_to_canonical`. `BilinearSpaceConverter` is an alias.

Alias of `SpaceConverter`.

### SpaceConverter

Same function as above.

### to_target

    to_target(converter, x)

Image of x in the target space. Blades of an isometry converter keep their weight in the metric.

### to_source

    to_source(converter, y)

Inverse of `to_target`.

### map_transformation_to_target

Matrix `A F A⁻¹` in the target space of a linear map F of the source space.

### map_transformation_to_source

Inverse of `map_transformation_to_target`.

### symmetric_to_inertia

    symmetric_to_inertia(space) -> SpaceConverter

Converter from a space to its `canonical_space` with the metric `diag(±1, 0)`.

### symmetric_to_diagonal

    symmetric_to_diagonal(space) -> SpaceConverter

As `symmetric_to_inertia` by an orthogonal matrix. The eigenvalues of the metric must be 1, -1 or 0.

### symmetric_to_euclidean

    symmetric_to_euclidean(space) -> SpaceConverter

Converter from a space with a positive definite metric to the `EuclideanQuadraticSpace`.

### WittMetricConverter

    witt_to_canonical(p, q, tolerances = nothing) -> SpaceConverter

Converter from the `WittQuadraticSpace` of signature (p, q) to its canonical space. Alias: `WittMetricConverter`.

### witt_to_canonical

Same function as above.

## src/similitudes/similitude.jl

Similitudes: scaled products of reflections (versors).

### Similitude

    Similitude{S}

The map `x ↦ s · H(n₁) H(n₂) … H(n_k) x` of a space of type `S` with the reflections `H(n) x = x − 2 ⟨x, n⟩ n / ⟨n, n⟩`. The last
normal acts first. The normals are stored, not the matrix, so the map is an exact isometry times s for any rounding errors.

Create it with `similitude`, `rotation`, `reflection`, `similitude_from_isometry_matrix` or
`exp(bivector)`. For a similitude `f`: `f(x)` applies it to a vector, a matrix of columns, a blade, a bivector or another
similitude (by conjugation), `f * g` or `f ∘ g` is the composition (g acts first), and `inv(f)` is the inverse.

Aliases: `GrassmannSimilitude`, `EuclideanSimilitude`, `CanonicalSimilitude`, `SylvesterSimilitude`, `WittSimilitude`.

### similitude

    similitude(space, normals, scale = 1)

The similitude with the given reflection normals: a matrix with one column for each normal, a list of vectors, or one vector.
Raises `GeometryError` for a zero or null normal.

### identity_similitude

The similitude `x ↦ scale · x`.

### scaling_factor

    scaling_factor(similitude)

The factor s of a similitude.

### reflection_vectors_matrix

    reflection_vectors_matrix(similitude)

The normals as columns. Do not modify the result; `get_reflection_vectors_matrix` returns a copy.

### get_reflection_vectors_matrix

Copy of the normals of a similitude, as the columns of a matrix.

### get_reflection_vector

The i-th normal of a similitude.

### reflection_count

Number of reflections of a similitude.

### count_negative_norm_reflections

Number of normals with `⟨n, n⟩ < 0`.

### is_proper_rotation

True if the number of reflections is even.

### is_in_identity_component

    is_in_identity_component(similitude)

True if the isometry part can be deformed to the identity: the numbers of normals with positive and with negative squares are
both even.

### is_scaled_rotation

True if the scale is positive and the isometry is in the identity component.

### is_rotation

True if the scale is 1 and the isometry is in the identity component.

### has_bivector_logarithm

    has_bivector_logarithm(similitude)

True if the isometry part is the exponential of a bivector. In an indefinite metric this fails for some maps of the identity
component.

### map_vector

    map_vector(f, v)

Image of a vector, also written `f(v)`. The rounding errors of the reflections are compensated.

### map_column_vectors

    map_column_vectors(f, X)

Images of the columns of a matrix, also written `f(X)`.

### get_isometry_matrix

Matrix of the isometry part `H(n₁) … H(n_k)`.

### get_similarity_matrix

Matrix of the map, including the scale.

### map_subspace

    map_subspace(f, blade)

Image of a blade, also written `f(blade)`. The weight changes by `s^k`.

### map_bivector

Image of a bivector, also written `f(bivector)`.

### map_similitude

The conjugate `f g f⁻¹` of a similitude, also written `f(g)`.

### compose

    compose(f, g)

The similitude `x ↦ f(g(x))`, also written `f * g` or `f ∘ g`.

### get_inverse

    get_inverse(similitude)

The inverse map. Also written `inv(f)`.

### with_scaling_factor

The same isometry with another scale.

### normalize_reflections

The same map with normals of the square 1 or -1.

### get_reflection_hyperplane

Hyperplane of the i-th reflection as a blade.

### get_reflection_hyperplanes

Hyperplanes of all reflections as blades.

### get_logarithm_matrix

    get_logarithm_matrix(similitude)

The generator L with `exp(L)` equal to the isometry part. The scale must be positive and the isometry in the identity
component.

### get_logarithm_bivector

    get_logarithm_bivector(similitude)

The bivector B with `exp(B)` equal to the isometry part. Also written `log(f)`.

### get_primary_rotation_angle

    get_primary_rotation_angle(similitude)

Largest rotation angle in [0, π] of a rotation with a Euclidean metric; NaN for an odd number of reflections.

### get_invariant_vector_subspaces

Blades of grade 1 that the isometry maps to multiples of themselves, one for each independent real eigenvector.

### get_invariant_bivector_subspaces

Blades of grade 2 that the isometry turns inside themselves, one for each pair of complex eigenvalues.

### get_eigenvectors

    get_eigenvectors(similitude) -> Vector{Pair{ComplexF64, Vector{ComplexF64}}}

Eigenvalues and Euclidean unit eigenvectors of the isometry part. Complex eigenvalues are listed as conjugate pairs.

### is_invariant_subspace

    is_invariant_subspace(similitude, blade)

True if the similitude maps the subspace of a blade to itself.

## src/spaces/canonical.jl

Canonical spaces: M = diag(η) with η in {1, -1, 0}. All kernels for isometries work in these coordinates.

### CanonicalQuadraticSpace

    CanonicalQuadraticSpace(eta, tolerances = nothing)

Space with the metric matrix `diag(eta)`. The entries of `eta` must be 1, -1 or 0; use
`SylvesterQuadraticSpace` for other diagonals.

Named signatures: `euclidean`, `anti_euclidean`, `semi_euclidean`, `minkowski`,
`lorentzian`, `galilean`, `from_signature` and `witt`.

```jldoctest
julia> signature(CanonicalQuadraticSpace([1, 1, -1]))
(2, 1, 0)
```

### euclidean

    euclidean(T = CanonicalQuadraticSpace, n, tolerances = nothing)

Space of type `T` with the signature `(n, 0)`.

### anti_euclidean

    anti_euclidean(T = CanonicalQuadraticSpace, n, tolerances = nothing)

Space of type `T` with the signature `(0, n)`.

### from_signature

    from_signature(T = CanonicalQuadraticSpace, p, q, r = 0; tolerances = nothing)

Space of type `T` with p positive, q negative and r zero squares, in this order.

### semi_euclidean

    semi_euclidean(T = CanonicalQuadraticSpace, p, q, tolerances = nothing)

Indefinite, non-degenerate space of type `T` with `p, q ≥ 1`.

### minkowski

    minkowski(T = CanonicalQuadraticSpace, n, tolerances = nothing)

Space of type `T` with the signature `(n − 1, 1)`. In canonical spaces the last basis vector has the square -1.

### lorentzian

    lorentzian(T = CanonicalQuadraticSpace, n, tolerances = nothing)

Space of type `T` with the signature `(1, n − 1)`.

### galilean

    galilean(T = CanonicalQuadraticSpace, n, tolerances = nothing)

Degenerate space of type `T` with the signature `(n − 1, 0, 1)`.

### witt

    witt(p, q, r = 0; tolerances = nothing)

Canonical space in the order of the Witt basis: `min(p, q)` pairs `(1, -1)`, then the remaining squares of one sign, then
r zeros.

## src/spaces/euclidean.jl

The two spaces with M = I.

### GrassmannSpace

    GrassmannSpace(n, tolerances = nothing)

ℝⁿ with M = I, for work that does not involve a metric: spans, unions, intersections, determinants. It has the same functions
as `EuclideanQuadraticSpace`.

### EuclideanQuadraticSpace

    EuclideanQuadraticSpace(n, tolerances = nothing)

ℝⁿ with the Euclidean metric M = I.

### IdentityMetricSpace

Union of the two spaces with the identity metric, `GrassmannSpace` and `EuclideanQuadraticSpace`.

### base_grassmann_space

    base_grassmann_space(x)

The `GrassmannSpace` of the same dimension and tolerances.

## src/spaces/factories.jl

Functions of a space that create blades, bivectors and similitudes.

### scalar

    scalar(space, w = 1)

Blade of grade 0 with the weight w.

### scalar_zero

The zero blade of grade 0.

### pseudoscalar

    pseudoscalar(space, w = 1)

The blade `w e₁ ∧ … ∧ e_n`.

### vector

    vector(space, v, weight = 1)
    vector(space, x₁, x₂, …)

Blade of grade 1. The second form fills missing coordinates with zeros. A vector of length zero gives the zero blade.

### vector_zero

The zero blade; the same as `scalar_zero`.

### basis_subspace

    basis_subspace(space, i, j, …; weight = 1)

The blade `weight · e_i ∧ e_j ∧ …` of standard basis vectors.

### basis_subspaces

    basis_subspaces(space)
    basis_subspaces(space, k)

All basis blades of a space, or those of grade k.

### subspace_from_blade_terms

    subspace_from_blade_terms(space, terms)

The blade with the given coordinates in the exterior algebra, for example `Dict([1, 2] => 2, [1, 3] => -1)` or a list of such
pairs. The order of the indices gives the sign. All terms must have the same grade and form a blade; this is not checked for the
terms that do not contain at least k − 1 indices of the largest one.

### bivector_subspace

    bivector_subspace(space, u, v, weight = 1)

The blade `weight · u ∧ v`.

### bivector_subspace_2d

The blade `xy e₁₂` of a space of two dimensions.

### bivector_subspace_3d

The blade `xy e₁₂ + xz e₁₃ + yz e₂₃` of a space of three dimensions.

### trivector_3d

The blade `w e₁₂₃` of a space of three dimensions.

### bivector_subspace_from_matrix

    bivector_subspace_from_matrix(space, C)

The blade of grade 2 with the skew coefficient matrix C. Raises `GeometryError` if C is not a single blade.

### hyperplane_from_euclidean_normal

    hyperplane_from_normal(space, normal, weight = 1)

The blade of grade n − 1 that is orthogonal to `normal` in the Euclidean sense, with the weight `weight · ‖normal‖`, oriented so
that `get_euclidean_oriented_hyperplane_normal` returns the normal. Alias: `hyperplane_from_euclidean_normal`.

### hyperplane_from_normal

Same function as above.

### concatenate_bases

    concatenate_bases(blades…)

The frames of several blades side by side.

### zero_bivector

The bivector zero.

### bivector_from_isometry_generator_matrix

    bivector_from_isometry_generator_matrix(space, L)

The bivector with the metric-skew generator L.

### bivector_from_rotor_matrix

    bivector_from_rotor_matrix(space, R)

The bivector B with `exp(B) = R`.

### bivector_from_rotor_similitude

The bivector of the isometry part of a similitude; the same as `get_logarithm_bivector`.

### bivector_from_outer_product

The bivector `u ∧ v`.

### bivector_from_subspace

The bivector of a blade of grade 2.

### bivector_from_subspace_sum

The sum of blades of grade 2.

### similitude_from_isometry_matrix

    similitude_from_isometry_matrix(space, A, scale = 1)

The similitude `x ↦ scale · A x` for an isometry A, with the smallest possible number of reflections (see
`get_reflection_normals`).

### similitude_from_similarity_matrix

    similitude_from_similarity_matrix(space, A)

The similitude of a matrix `A = s R` with an isometry R and `s > 0`.

### similitude_from_bivector

    similitude_from_bivector(space, bivector, scale = 1)
    similitude_from_bivector(space, blade, scale = 1)

`scale · exp(L)` for a bivector or a blade of grade 2.

### similitude_from_bivector_coefficients_matrix

Similitude `exp(C M)` for a skew coefficient matrix C.

### similitude_from_bivector_isometry_generator_matrix

    similitude_from_bivector_isometry_generator_matrix(space, L)

Similitude `exp(L)` for a metric-skew matrix L. Alias: `similitude_from_bivector_matrix`.

### similitude_from_bivector_matrix

Same function as above.

### rotation

    rotation(space, plane, angle)

Rotation in the plane of a blade of grade 2 with an orthonormal frame (u, v): u turns towards v by the angle. In an indefinite
metric this is `exp(−angle · u ∧ v)`, for example a boost.

### composite_rotation

    composite_rotation(space, (plane, angle), …)

Product of rotations; the first pair acts first.

### reflection

    reflection(space, blade)

Reflection in the subspace of a blade: the subspace is fixed and its orthogonal complement reversed.

### composite_reflection

    composite_reflection(space, blades…)

Product of reflections in subspaces; the first one acts first.

### subspace_from_points

    subspace_from_points(space, points, k, weight = 1)

The k-dimensional subspace through the origin with the smallest sum of squared distances to the points.

### get_affine_flat_attitude_center

    get_affine_flat_attitude_center(space, points) -> (blade, center)

Direction blade and centre of the affine flat that the points span.

### get_affine_flat_normal_distance

    get_affine_flat_normal_distance(space, points) -> (blade, distance)

Dual of the direction blade of the flat through the points, and the distance of the flat from the origin. For a hyperplane the
distance has the sign of the normal.

### get_subspace_sphere

    get_subspace_sphere(space, points) -> (blade, center, radius)

The sphere through the points in the affine flat that they span, and the direction blade of the flat.

### random_similitude

    random_similitude(space, rng = default_rng(), k = 2, scale = 1)

Similitude with k random normals that are orthogonal to each other in the metric.

### random_similitude_with_log

Similitude with an even number of independent random normals and a positive scale, which has a logarithm (Euclidean metric).

### random_subspace

    random_subspace(space, k, rng = default_rng(), lo = -1, hi = 1)

Random blade of grade k with a weight that is uniform in `[lo, hi)`. Also `random_scalar`, `random_vector`,
`random_bivector_subspace` and `random_hyperplane` with the arguments `(space, rng, lo, hi)`.

### random_scalar

Random blade of grade 0. See `random_subspace`.

### random_vector

Random blade of grade 1. See `random_subspace`.

### random_bivector_subspace

Random blade of grade 2. See `random_subspace`.

### random_hyperplane

Random blade of grade n − 1. See `random_subspace`.

### random_bivector

    random_bivector(space, rng = default_rng(), lo = -1, hi = 1)

Bivector with uniform random coefficients in `[lo, hi)`.

## src/spaces/frames.jl

Isometries that fit one frame to another, and reciprocal frames.

### get_reciprocal_frame

    get_reciprocal_frame(space, F)

The frame X in the span of F with `Xᵀ M F = I`. For dependent columns or a singular Gram matrix, the pseudo-inverse of the Gram
matrix is used.

### get_optimal_frame_isometry_matrix

    get_optimal_frame_isometry_matrix(space, A, B, weights = nothing)

Isometry R of the metric that maps the frame A to the frame B.

For a positive definite metric R minimises `Σ wᵢ ‖R aᵢ − bᵢ‖²` in the metric norm. For other metrics that sum has no useful
minimum: R is the isometry nearest to the linear map between the frames, found by the metric version of Newton's iteration
for the polar decomposition, and the weights are not used. If the frames are related by an isometry, R maps A to B exactly.

### get_optimal_frame_rotation_matrix

    get_optimal_frame_rotation_matrix(space, A, B, weights = nothing)

As `get_optimal_frame_isometry_matrix`, with determinant 1.

### get_optimal_subspace_rotation_matrix

    get_optimal_subspace_rotation_matrix(space, A, B)

Rotation that takes the span of A to the span of B. For the Euclidean metric it is the direct rotation, which turns each
principal direction by its principal angle.

### align_bases

    align_bases(space, source, target) -> (R * source, R)

Isometry R that fits the source frame to the target frame, and the moved frame.

## src/spaces/interface.jl

The space hierarchy, and everything that is the same for each representation of a metric.

### AbstractQuadraticSpace

    AbstractQuadraticSpace

Supertype of all spaces: ℝⁿ with a symmetric bilinear form `⟨u, v⟩ = uᵀ M v`.

### Space

Same function as above.

### QuadraticSpace

    QuadraticSpace <: AbstractQuadraticSpace

Supertype of the metric spaces, that is, of all spaces except `GrassmannSpace`.

### base_metric_space

    canonical_space(space) -> CanonicalQuadraticSpace

The space `diag(η)` with the same signature that the coordinate maps of `space` lead to.

### canonical_space

Same function as above.

### to_canonical_space

Same function as above.

### map_column_vectors_to_base_space

    map_to_canonical(space, x)

Coordinates of a vector, or of the columns of a matrix, in `canonical_space``(space)`.

### map_column_vectors_to_canonical

Same function as above.

### map_to_canonical

Same function as above.

### map_vector_to_base_space

Same function as above.

### map_vector_to_canonical

Same function as above.

### map_column_vectors_from_base_space

    map_from_canonical(space, x)

Inverse of `map_to_canonical`.

### map_column_vectors_from_canonical

Same function as above.

### map_from_canonical

Same function as above.

### map_vector_from_base_space

Same function as above.

### map_vector_from_canonical

Same function as above.

### map_covector_to_canonical

    map_covector_to_canonical(space, x)

Apply the inverse transpose of `map_to_canonical`, the map of covectors.

### map_covector_from_canonical

    map_covector_from_canonical(space, x)

Apply the transpose of `map_to_canonical`.

### apply_metric

    apply_metric(space, x)

`M x` for a vector or for the columns of a matrix.

### metric_matrix

    metric_matrix(space) -> Matrix{Float64}

The metric matrix M. Do not modify the result; `get_metric_matrix` returns a copy.

### metric_matrix_inverse

    metric_matrix_inverse(space)

`M⁻¹`, or the pseudo-inverse if the metric is degenerate. Do not modify the result.

### dimensions

    dimensions(x)

Dimension n of the space of `x` (a space, bivector or converter).

### tolerances

    tolerances(x) -> Tolerances

The tolerances of a space, or of the space of an element.

### metric_entry_scale

    metric_entry_scale(space)

Largest absolute value of the metric matrix.

### metric_rank

    metric_rank(space)

Rank of the metric matrix.

### signature

    signature(space) -> (p, q, r)

Numbers of positive, negative and zero eigenvalues of the metric.

### is_degenerate

True if the metric matrix is singular.

### is_positive_definite

True if all eigenvalues of the metric are positive.

### is_negative_definite

True if all eigenvalues of the metric are negative.

### is_definite

True if the metric is positive or negative definite.

### is_pseudo_euclidean

True if the metric is not degenerate.

### is_euclidean

True if the metric matrix is the identity.

### is_non_euclidean

True if the metric matrix is not the identity.

### is_minkowski

True if the metric matrix is `diag(1, …, 1, -1)`. See `has_minkowski_signature` for a test in any basis.

### is_galilean

True if the metric matrix is `diag(1, …, 1, 0)`. See `has_galilean_signature` for a test in any basis.

### is_diagonal

True if the metric matrix is diagonal.

### is_canonical

True if the metric matrix is diagonal with entries 1, -1 and 0.

### is_non_diagonal

True if the metric matrix is not diagonal.

### is_non_euclidean_diagonal

True if the metric matrix is diagonal, but not the identity.

### has_minkowski_signature

True for the signature `(n − 1, 1, 0)` with `n ≥ 2` in any basis.

### has_galilean_signature

True for the signature `(n − 1, 0, 1)` with `n ≥ 2` in any basis.

### is_same_metric

    is_same_metric(a, b)

True if two spaces have the same dimension and, to the equivalence tolerance, the same metric matrix.

### get_metric_matrix

Copy of the metric matrix.

### get_metric_matrix_inverse

Copy of the inverse (or pseudo-inverse) of the metric matrix.

### get_metric_matrix_diagonal

Diagonal of the metric matrix.

### metric_matrix_determinant

    metric_matrix_determinant(space) -> DeterminantData

Determinant of the metric matrix; unpacks as `sign, log_abs, value`.

### inverse_pseudoscalar_weight

    inverse_pseudoscalar_weight(space)

Weight of the inverse of the unit pseudoscalar, `(-1)^{n(n-1)/2} / det M`. Infinite for a degenerate metric.

### get_metric_weighted_vector

    get_metric_weighted_vector(space, v)

`M v`.

### get_metric_weighted_column_vectors

    get_metric_weighted_column_vectors(space, X)

`M X`.

### norm_squared

    norm_squared(space, v)
    norm_squared(bivector)

`⟨v, v⟩`, which can be negative.

### distance_squared

    distance_squared(space, u, v)

`⟨u − v, u − v⟩`.

### distance

    distance(space, u, v)

`sqrt(|⟨u − v, u − v⟩|)`.

### is_null_vector

    is_null_vector(space, v)

True if `v` is zero or `⟨v, v⟩` is negligible against `‖M‖ ‖v‖²`.

### basis_vector

    basis_vector(space, i)
    basis_vector(blade, i)

The i-th standard basis vector of a space, or the i-th vector of the orthonormal frame of a blade.

### basis_column_vectors

    basis_column_vectors(space, i, j, …)

The standard basis vectors with the given indices as the columns of a matrix.

### get_metric_gram_matrix

    get_metric_gram_matrix(space, B)

`Bᵀ M B`, exactly symmetric.

### is_metric_orthonormal

    is_metric_orthonormal(space, B)

True if the columns are pairwise orthogonal with `⟨b, b⟩ = 1`. Alias: `is_orthonormal`.

### is_orthonormal

Same function as above.

### is_metric_pseudo_orthonormal

    is_metric_pseudo_orthonormal(space, B)

True if the columns are pairwise orthogonal with `⟨b, b⟩` in {1, -1, 0}. Alias: `is_pseudo_orthonormal`.

### is_pseudo_orthonormal

Same function as above.

### is_isometry

    is_isometry(space, A)

True if `Aᵀ M A = M`. Alias: `is_metric_isometry`.

### is_metric_isometry

Same function as above.

### is_anti_isometry

    is_anti_isometry(space, A)

True if `Aᵀ M A = −M`.

### get_similarity_map_ratio

    get_similarity_map_ratio(space, A) -> (residual, sigma)

The factor σ that minimises `‖Aᵀ M A − σ M‖`, and that norm.

### is_similarity

    is_similarity(space, A) -> (is_similarity, sigma)

True if `Aᵀ M A = σ M`, and the factor σ.

### estimate_similarity_scale_squared

    estimate_similarity_scale_squared(space, A)

`tr(M⁻¹ Aᵀ M A) / rank M`, which is s² for the similarity `A = s R`.

### estimate_similarity_scale

    estimate_similarity_scale(space, A)

Square root of `estimate_similarity_scale_squared`, or NaN if that is not positive.

### is_metric_skew_symmetric

    is_metric_skew_symmetric(space, L)

True if `M L` is skew-symmetric, so that L generates isometries. Alias: `is_skew_symmetric`.

### is_skew_symmetric

Same function as above.

### is_bivector_exp

    is_bivector_exp(space, A)

True if A is an isometry of the form `exp(L)` with a bivector generator L.

### map_operator_to_base_space

    map_operator_to_canonical(space, A)

`T A T⁻¹`, the matrix of a linear map in canonical coordinates, where `T x` is `map_to_canonical(space, x)`.

### map_operator_to_canonical

Same function as above.

### map_operator_from_base_space

Inverse of `map_operator_to_canonical`.

### map_operator_from_canonical

Same function as above.

### map_bivector_to_base_space

    map_bivector_to_canonical(space, C)

`T C Tᵀ`, the coefficient matrix of a bivector in canonical coordinates.

### map_bivector_to_canonical

Same function as above.

### map_bivector_from_base_space

Inverse of `map_bivector_to_canonical`.

### map_bivector_from_canonical

Same function as above.

### map_bilinear_form_to_base_space

    map_bilinear_form_to_canonical(space, G)

`T⁻ᵀ G T⁻¹`, the matrix of a bilinear form in canonical coordinates.

### map_bilinear_form_to_canonical

Same function as above.

### map_bilinear_form_from_base_space

Inverse of `map_bilinear_form_to_canonical`.

### map_bilinear_form_from_canonical

Same function as above.

### bivector_isometry_generator_from_coefficients_matrix

    bivector_isometry_generator_from_coefficients_matrix(space, C)

The generator `L = C M`.

### bivector_coefficients_from_isometry_generator_matrix

    bivector_coefficients_from_isometry_generator_matrix(space, L)

The skew matrix C with `L = C M`. For a degenerate metric, the part of C inside the radical is not determined by L and is
set to zero.

### bivector_isometry_generator_matrix_from_rotor_matrix

    bivector_isometry_generator_matrix_from_rotor_matrix(space, R)

The real principal logarithm of an isometry R, a metric-skew matrix. Raises `GeometryError` if it does not exist.

### bivector_coefficients_matrix_from_rotor_matrix

    bivector_coefficients_matrix_from_rotor_matrix(space, R)

Coefficient matrix C of the logarithm of an isometry.

### exp_of_isometry_generator

    exp_of_isometry_generator(space, L)

`exp(L)` after projection of L on the metric-skew matrices.

### is_isometry_in_exp_image

    is_isometry_in_exp_image(space, A)

True if the isometry A has a real logarithm that is a bivector generator.

### get_reflection_normals

    get_reflection_normals(space, A) -> Matrix

Normals (columns) of the smallest product of reflections `A = H(n₁) H(n₂) …`.

### random_orthonormal_matrix

    random_orthonormal_matrix(space, rng = default_rng())

Random isometry: the exponential of a generator whose coefficients are uniform in `[-1, 1)`.

### random_bivector_isometry_generator_matrix

    random_bivector_isometry_generator_matrix(space, rng = default_rng(), lo = -1, hi = 1)

`C M` for a random skew matrix C with uniform entries.

### to_euclidean_space

    to_euclidean_space(space)

The `EuclideanQuadraticSpace` of the same dimension. The metric must be the identity.

### to_sylvester_space

    to_sylvester_space(space, Q = I)

The `SylvesterQuadraticSpace` with the metric matrix `Q M Qᵀ` for an orthogonal matrix Q.

## src/spaces/spectra.jl

Eigenspaces of linear maps from the real Schur form.

### get_generalized_eigenspaces

    get_generalized_eigenspaces(space, A) -> Vector{Pair{ComplexF64, Subspace}}

The invariant subspaces of the generalized eigenvalues of A, whose dimensions add up to n. A pair of complex eigenvalues is
listed once, with a positive imaginary part. Also called `get_invariant_eigenspaces`.

### get_invariant_eigenspaces

Same function as above.

### get_standard_eigenspaces

    get_standard_eigenspaces(space, A) -> Vector{Pair{ComplexF64, Subspace}}

The eigenspaces of A. Unlike `get_generalized_eigenspaces`, they contain only true eigenvectors, so for a defective
map the dimensions add up to less than n.

## src/spaces/sylvester.jl

Sylvester spaces: any symmetric metric matrix.

### SylvesterQuadraticSpace

    SylvesterQuadraticSpace(M, tolerances = nothing)
    SylvesterQuadraticSpace(canonical, s, Q, tolerances = nothing)

Space with any symmetric metric matrix, stored as `M = Q diag(s η) Qᵀ` with an orthogonal matrix Q, positive scales s and
the signature η of a `CanonicalQuadraticSpace`. The map to canonical coordinates is `x ↦ diag(√s) Qᵀ x`.

The first form computes this from the eigenvalues of M. Eigenvalues up to `tolerances.zero` times the largest one count as
zero.

### diagonal_space

    diagonal_space(d, tolerances = nothing)

`SylvesterQuadraticSpace` with the metric matrix `diag(d)` for any finite entries.

### orthogonal_frame

Orthogonal matrix Q of `M = Q diag(s η) Qᵀ`. Do not modify the result.

### squared_scaling_vector

Scales s of `M = Q diag(s η) Qᵀ`. Do not modify the result.

### is_unit_scaling

True if all scales of the space are 1.

### get_metric_orthogonal_basis

    get_metric_orthogonal_basis(space, B)
    get_metric_orthogonal_basis(blade)

Basis of the same span whose Gram matrix `Bᵀ M B` is diagonal, from the eigenvectors of that matrix.

### get_metric_orthogonal_basis_via_mgs

    get_metric_orthogonal_basis_via_mgs(space, B)

As `get_metric_orthogonal_basis`, by the Gram–Schmidt process, which keeps the flag of the leading columns. Raises
`GeometryError` if it meets a null vector.

## src/spaces/witt.jl

Witt spaces: a basis of null pairs and a definite tail.

### WittQuadraticSpace

    WittQuadraticSpace(p, q, tolerances = nothing)

Non-degenerate space of signature (p, q) in a Witt basis: `r = min(p, q)` pairs of null vectors with `⟨a, b⟩ = 1`, followed
by `|p − q|` vectors with the square 1 (if p > q) or -1.

The null pair (a, b) corresponds to the canonical vectors `e₊ = (a + b)/√2` and `e₋ = (a − b)/√2`. The canonical space has the
order (p positive, q negative).

### positive_dimensions

Number p of positive squares of the signature.

### negative_dimensions

Number q of negative squares of the signature.

### null_pair_count

Number `min(p, q)` of null pairs of the Witt basis.

### tail_dimensions

Number `|p − q|` of basis vectors after the null pairs.

### tail_sign

Square (1 or -1) of the basis vectors after the null pairs.

### get_hadamard_matrix

    get_hadamard_matrix(space::WittQuadraticSpace)

Orthogonal matrix H with `x_witt = H x_canonical`, so that `M = H diag(η) Hᵀ`.

## src/subspaces/analysis.jl

Angles, distances, means, interpolation, constrained least squares and alignment of subspaces.

### get_principal_angles

    get_principal_angles(a, b) -> Vector

Principal angles between two subspaces.

For the Euclidean metric they are in ascending order in [0, π/2]. If the metric is definite on the span of both subspaces, they
are the angles in that metric. Otherwise the values are `acos σ` for the metric singular values σ ≤ 1 and `acosh σ` (rapidities)
for σ > 1, in descending order; on an indefinite span they depend on the coordinates and not only on the metric. For a scalar blade the
result is `[π/2]`.

### get_min_principal_angle

Smallest of the `get_principal_angles`.

### get_max_principal_angle

Largest of the `get_principal_angles`.

### get_gap_distance

    get_gap_distance(a, b)

Sine of the largest principal angle, in [0, 1]. It is 1 for subspaces of different dimensions.

### get_geodesic_distance

    get_geodesic_distance(a, b)

Root mean square of the principal angles. Missing angles of subspaces with different dimensions count as π/2.

### get_chordal_distance

    get_chordal_distance(a, b)

`sqrt(Σ sin²θ)` over the Euclidean principal angles of two subspaces of the same dimension.

### get_blade_distance

    get_blade_distance(a, b)

Euclidean norm of the difference `A − B` in the exterior algebra, including weights and orientations.

### get_volume_overlap

    get_volume_overlap(a, b)

`|det(Q_Aᵀ Q_B)|`, the product of the cosines of the principal angles (0 for different dimensions).

### get_frechet_variance

    get_frechet_variance(blade, blades)

Mean of the squared chordal distances from a blade to a list of blades.

### get_karcher_mean

    get_karcher_mean(blades, max_iterations = 30)

Mean of subspaces of the same dimension: the point on the Grassmann manifold with the smallest sum of squared geodesic
distances. The weight is the mean of the sizes, with the sign of the majority of the orientations.

### solve_constrained_least_squares

    solve_constrained_least_squares(blade, A, b)

The x in the subspace with the smallest `‖A x − b‖`.

### solve_constrained_total_least_squares

    solve_constrained_total_least_squares(blade, A, b)

As `solve_constrained_least_squares`, for errors in both A and b (total least squares).

### align_with_basis

    align_with_basis(blade, k = grade(blade)) -> (aligned, similitude)

Map the first k frame vectors of a blade to coordinate axes (up to sign) by reflections. `aligned` is the image of the blade
under the similitude. Only for the Euclidean metric.

### align_with_subspace

    align_with_subspace(blade, target) -> (aligned, similitude)

Map the frame vectors of a blade to those of a target blade by reflections. Only for the Euclidean metric.

### align_to

    align_to(blade, target)

Rotate a blade onto the subspace of `target` by the rotation of `get_optimal_subspace_rotation_matrix`.

### get_optimal_basis_rotation_matrix

    get_optimal_basis_rotation_matrix(a, b, weights = nothing)

Rotation that fits the frame of a to the frame of b, vector by vector.

## src/subspaces/products.jl

Products, involutions, duals, projections and set operations of blades.

### ga_reverse

Reverse of a blade, `(-1)^{k(k-1)/2} A`, times an optional factor. Also written `~A`.

### ga_grade_involution

Grade involution of a blade, `(-1)^k A`, times an optional factor.

### ga_clifford_conjugate

Clifford conjugate of a blade, `(-1)^{k(k+1)/2} A`, times an optional factor.

### ga_hermitian_conjugate

    ga_hermitian_conjugate(blade, factor = 1)

The reverse with the sign of `det G`, so that its product with the blade is not negative. Zero for a null blade.

### ga_inverse

    ga_inverse(blade, factor = 1)

`factor · A⁻¹` with `A A⁻¹ = 1`. Also written `inv(A)`. Raises `GeometryError` for a null blade.

### ga_hermitian_inverse

`ga_hermitian_conjugate` divided by `hermitian_norm_squared`.

### ga_exp

    ga_exp(blade) -> (scalar, bivector_part)

Exponential of a blade of grade 2 in the geometric algebra: `cos α + A sin α / α` if `A² = −α²`, the hyperbolic functions if
`A² = α²`, and `1 + A` if `A² = 0`.

### direct_sum

    outer_product(a, b, …)

`A ∧ B ∧ …`, also written `A ∧ B`. It is zero if the subspaces are not independent. Alias: `ga_op`.

### ga_op

Same function as above.

### outer_product

Same function as above.

### ∧

    a ∧ b

Outer product of blades, multivectors, or numbers. Type `\wedge` and press TAB.

### ga_sp

The `inner_product` of two blades as a blade of grade 0.

### ga_lcp

    left_contraction(a, b)

`A ⌋ B`, the part of `A B` with the grade `k_B − k_A`: the vectors of B that are orthogonal to A. Alias: `ga_lcp`.

### left_contraction

Same function as above.

### ga_rcp

    right_contraction(a, b)

`A ⌊ B`, the part of `A B` with the grade `k_A − k_B`. Alias: `ga_rcp`.

### right_contraction

Same function as above.

### ga_fdp

    symmetric_inner_product(a, b)

The left or right contraction of the blade of smaller grade on the other one (Hestenes' inner product). Alias: `ga_fdp`.

### symmetric_inner_product

Same function as above.

### vector_left_contraction

`v ⌋ A` for a vector v.

### vector_right_contraction

`A ⌊ v` for a vector v.

### get_hodge_dual_data

    get_hodge_dual_data(blade) -> (weight, basis)

Orthonormal frame B of the Euclidean complement and the weight w with `Q ∧ B = I` for `det [Q B] = 1`.

### hodge_dual

    hodge_dual(blade, factor = 1)

The blade D of the Euclidean orthogonal complement with `A ∧ D = w² · factor · I`. The metric is not used.

### hodge_undual

Inverse of `hodge_dual`.

### ga_undual

    ga_undual(blade, factor = 1)

`factor · A I`, up to the reverse: the contraction `A ⌋ I` with the unit pseudoscalar `I = e₁ ∧ … ∧ e_n`. It exists for every
metric and is zero if the metric is degenerate on A in a way that loses a dimension.

### ga_dual

    ga_dual(blade, factor = 1)

`factor · A ⌋ I⁻¹`. Raises `GeometryError` for a degenerate metric, in which the pseudoscalar has no inverse; use
`ga_undual` there. `ga_undual(ga_dual(A)) = A`.

### complement

    complement(blade, weight = 1)

Blade of the metric orthogonal complement C with the given weight, oriented so that `det [Q C] > 0`. For a blade that fills
the space it is the scalar `weight · sign det Q`.

### get_euclidean_oriented_hyperplane_normal

    get_euclidean_oriented_hyperplane_normal(blade)

Euclidean normal of a blade of grade n − 1, with the length |w| and the orientation of `hodge_dual`.
Inverse of `hyperplane_from_normal`. Alias: `get_grassmann_oriented_hyperplane_normal`.

### get_grassmann_oriented_hyperplane_normal

Same function as above.

### get_reciprocal_subspace

    get_reciprocal_subspace(blade)

The parallel blade R with the scalar product `A ⋅ R = 1`.

### get_reciprocal_basis

    get_reciprocal_basis(blade)

`Q G⁺`, the frame X in the subspace with `Xᵀ M Q = I`.

### map_using

    map_using(x, A)

Image of a blade or bivector under a linear map (a matrix or a `Similitude`). A blade becomes zero if the map loses a
dimension of it.

### rotate_using

    rotate_using(blade, planes)

Rotate a blade by a list of plane rotations `(u, v, angle)` with orthonormal vectors u and v; the first one is applied first.

### map_using_cga_musical_isomorphism

    map_using_cga_musical_isomorphism(blade)

The self-inverse map `e₊ ↦ (5 e₊ + 3 e₋)/4`, `e₋ ↦ −(3 e₊ + 5 e₋)/4` of conformal space, which maps the null vectors
`e_o` to `−e_∞` and `e_∞` to `−e_o`. The identity for a Euclidean space.

### zero_out_first_rows

Set the first k coordinates of all vectors of a blade to zero.

### zero_out_last_rows

Set the last k coordinates of all vectors of a blade to zero.

### project_vector

    project_vector(blade, v)
    project_vector(bivector, v)

Metric orthogonal projection of a vector on the subspace of a blade, or on the support of a bivector.

### project_column_vectors

Projection of the columns of a matrix on the subspace of a blade.

### reject_vector

    reject_vector(blade, v)

`v − project_vector(blade, v)`, or exactly zero if v is in the subspace to the geometric tolerance.

### project_subspace

    project_subspace(a, b)

Projection of the blade b on the subspace of a. Zero if the projection loses a dimension.

### reject_subspace

    reject_subspace(a, b)

The blade of the rejections of the vectors of b from the subspace of a. Zero if that loses a dimension.

### get_projection_matrix

Matrix `Q G⁺ Qᵀ M` of the projection on the subspace of a blade.

### get_reflection_matrix

Matrix `2 P − I` of the reflection in the subspace of a blade.

### reflect_vector

    reflect_vector(blade, v)

`2 P v − v`: the subspace is fixed and its orthogonal complement is reversed.

### reflect_column_vectors

`reflect_vector` for the columns of a matrix.

### reflect_subspace

    reflect_subspace(mirror, b)

Reflection of the blade b in the subspace of `mirror`, applied to each vector of b. The function
`reflect_in_subspace``(b, mirror)` has the arguments in the other order.

### reflect_in_subspace

    reflect_in_subspace(x, mirror)

Reflection of a blade, bivector or similitude in the subspace of `mirror`.

### opns_reflect_in_opns_subspace

Reflection of a direct (OPNS) blade in a direct mirror.

### opns_reflect_in_ipns_subspace

Reflection of a direct (OPNS) blade in a mirror given by its dual.

### ipns_reflect_in_opns_subspace

Reflection of a dual (IPNS) blade in a direct mirror.

### ipns_reflect_in_ipns_subspace

Reflection of a dual (IPNS) blade in a mirror given by its dual.

### subtract_normal_component

    subtract_normal_component(blade, normal, factor)

Apply `x ↦ x − factor ⟨x, n⟩ n / ⟨n, n⟩` to a blade: a projection on the hyperplane for the factor 1, a reflection for 2.

### reflect_in_hyperplane

    reflect_in_hyperplane(x, normal)

Reflection of a blade, bivector or similitude in the hyperplane orthogonal to `normal`.

### project_on_hyperplane

Projection of a blade on the hyperplane orthogonal to `normal`.

### to_local_coordinates

Coordinates `Qᵀ x` of a vector in the orthonormal frame of a blade.

### to_world_coordinates

The vector `Q y` with the coordinates y in the orthonormal frame of a blade.

### meet

    meet(a, b)

The common subspace of two blades with the weight 1, or the zero scalar if they have only the zero vector in common.
Alias: `intersect(a, b)`.

### symmetric_difference

    symmetric_difference(a, b)

The Euclidean orthogonal complement of the `meet` inside the `join`, with the weight 1. Alias: `symdiff(a, b)`.

### decompose

    decompose(a, v, b) -> (x, y)

Split `v = x + y` with x in the subspace of a and y in the subspace of b. The parts are oblique, not orthogonal projections. If
`v` is not in the sum of the subspaces, its metric projection on the sum is split.

### factor_out

    factor_out(a, b)

The blade C with `C ∧ B = A`, orthogonal to B in the Euclidean sense. B must be contained in A.

### factor_out_vector

    factor_out_vector(blade, v)

The blade B with `B ∧ v = A` for a vector v in the subspace.

### factor_out_projection_of_vector

The blade B with `B ∧ P(v) = A`, where `P(v)` is the metric projection of v on the subspace.

### inverse_projection_of_vector

Inverse `P(v) / ⟨P(v), P(v)⟩` of the metric projection of v on the subspace, as a blade of grade 1.

### randomize_basis

    randomize_basis(blade, rng = default_rng(); ignore_orientation = false)

The same blade with a random orthonormal frame.

### filter_basis_vectors

The blade of the frame vectors for which `predicate` is true, with the same weight.

## src/subspaces/subspace.jl

Weighted subspaces (blades).

### Subspace

    Subspace{S}

A blade (weighted, oriented subspace) of a space of type `S`: an orthonormal frame `basis_matrix` and a
`weight`. Blades are immutable. Create them with `subspace`, `vector`, `scalar`,
`pseudoscalar` and the other factories of a space.

Aliases: `GrassmannSubspace`, `EuclideanSubspace`, `CanonicalSubspace`, `SylvesterSubspace`, `WittSubspace`.

Operators: `A + B`, `A - B` (if the sum is a blade), `2A`, `A / 2`, `A ∧ B` (outer product), `~A` (reverse), and
`A ⋅ B` (scalar product).

### subspace

    subspace(space, basis, weight = 1; assume_orthonormal = false)

The blade `weight · b₁ ∧ b₂ ∧ …` of the columns of a matrix, or of a list of vectors.

The columns are orthonormalised and the weight takes up their volume. Dependent columns are dropped, so the result is the
span with a smaller grade; use `outer_product` if the result must be zero in that case. With `assume_orthonormal` the
columns are used as they are.

    subspace(space, blade)

The blade with the same frame and weight in another space of the same dimension. Alias: `set_space(blade, space)`.

### base_space

    base_space(x)

The space of a blade, bivector or similitude.

### basis_matrix

    basis_matrix(blade)

The n × k frame with orthonormal columns (in the Euclidean sense). Do not modify the result; `get_basis_matrix` returns
a copy.

### weight

    weight(blade)

The weight w of `A = w q₁ ∧ … ∧ q_k`.

### abs_weight

`|weight(blade)|`

### space_dimensions

Dimension n of the space of a blade or similitude.

### subspace_dimensions

Dimension k of the subspace of a blade.

### dual_subspace_dimensions

Dimension `n − k` of the dual of a blade.

### grade

    grade(x)

Grade of a blade or bivector.

### base_grassmann_subspace

The same blade in the `GrassmannSpace` of the same dimension.

### get_basis_matrix

Copy of the orthonormal frame.

### get_weighted_basis_matrix

The orthonormal frame times the weight.

### basis_vectors

The vectors of the orthonormal frame as a list.

### basis_vectors_as_subspaces

The vectors of the orthonormal frame as blades of grade 1.

### spanning_vectors

    spanning_vectors(blade)

k vectors of the same length whose outer product is the blade.

### spanning_vectors_as_subspaces

The `spanning_vectors` as blades of grade 1.

### to_vector

    to_vector(blade)

The vector of a blade of grade 1.

### get_bivector_matrix

    get_bivector_matrix(blade)

The skew matrix `w (u vᵀ − v uᵀ)` of a blade of grade 2.

### metric_weighted_basis

    metric_weighted_basis(blade)

`M Q`. Do not modify the result.

### metric_gram_matrix

    metric_gram_matrix(blade)

`G = Qᵀ M Q`. Do not modify the result.

### weighted_metric_gram_matrix

    weighted_metric_gram_matrix(blade)

Gram matrix of a frame whose outer product is the blade: G scaled by `|w|^{2/k}`, with the last vector reversed for a negative
weight. Its determinant is `w² det G`.

### metric_gram_matrix_determinant

    metric_gram_matrix_determinant(blade) -> DeterminantData

`det G`; unpacks as `sign, log_abs, value`.

### metric_gram_rank

Rank of the Gram matrix G. It is smaller than the grade if the blade is null.

### metric_gram_pseudo_inverse

Pseudo-inverse of the Gram matrix G.

### metric_inverse_square_root

`|G|^{-1/2}`, which turns the frame into a metric-orthonormal one.

### is_null

    is_null(blade)

True if the metric is degenerate on the subspace, so that the blade has no inverse.

### get_metric_cross_matrix

    get_metric_cross_matrix(blade, X)

`Qᵀ M X`.

### get_metric_cross_vector

    get_metric_cross_vector(blade, v)

`Qᵀ M v`.

### get_cross_gram_matrix

    get_cross_gram_matrix(a, b)

`Q_Aᵀ M Q_B`.

### is_valid

    is_valid(x)

True if the stored data are finite and consistent; for a blade, if its frame is orthonormal.

    is_valid(tolerances)

True if every tolerance is finite and positive.

### is_zero

True if the weight is exactly zero.

### is_near_zero

True if the weight is at most the zero tolerance.

### is_near_unit_weight

True if the weight is 1 or -1 to the equivalence tolerance.

### is_scalar

True for a blade of grade 0.

### is_vector

True for a blade of grade 1.

### is_bivector

True for a blade of grade 2.

### is_trivector

True for a blade of grade 3.

### is_of_grade

True for a blade of grade k.

### is_same_span

    is_same_span(a, b)

True if two blades span the same subspace.

### is_same_oriented_span

    is_same_oriented_span(a, b)

True if two blades span the same subspace with the same orientation, that is, `A = c B` with `c > 0`.

### is_same_subspace

    is_same_subspace(a, b)

True if two blades are equal: same span, orientation and weight.

### is_negative_subspace

True if `A = −B`.

### is_same_unoriented_subspace

True if `A = B` or `A = −B`.

### get_relative_scale

    get_relative_scale(a, b)

The factor c with `A = c B` for parallel blades.

### is_orthogonal_to

True if every vector of one subspace is orthogonal to the other one in the metric.

### is_isoclinic_to

True if all (Euclidean) principal angles between two subspaces are equal.

### contains_vector

    contains_vector(blade, v)

True if v is in the subspace. The same test is `v in blade`.

### magnitude_squared

    magnitude_squared(blade)

`w² det G`, the squared norm of a blade. It can be negative.

### magnitude

    magnitude(x)

`sqrt(|norm²|)` of a blade or bivector.

### hermitian_norm_squared

`|magnitude_squared(blade)|`

### hermitian_norm

Square root of `hermitian_norm_squared`.

### squared

    squared(blade)

The geometric square `A A`, a number.

### metric_volume

    metric_volume(blade)

`sqrt(|det G|)`, the metric volume of the orthonormal frame.

### pseudoscalar_orientation

    pseudoscalar_orientation(blade)

Sign of the determinant of the frame of a blade that fills the space (0 for a zero blade).

### pseudoscalar_scaling_factor

Weight of a full-grade blade relative to the unit pseudoscalar, times the `metric_volume`.

### get_volume_contraction_factor

    get_volume_contraction_factor(a, b)

Ratio of the metric volumes of the frames of `b` and `a`, or 0 if one of the blades is zero or null.

### get_effective_volume_contraction_factor

As `get_volume_contraction_factor`, including the weights: the ratio of the magnitudes.

### with_weight

The blade with another weight.

### with_scaled_weight

The blade with its weight multiplied by a factor.

### divide_by_magnitude

The blade divided by its `magnitude`.

### divide_by_magnitude_squared

The blade divided by its `magnitude_squared`.

## src/subspaces/text.jl

Coordinates of blades in the exterior algebra, and text output.

### combinations

    combinations(n, k)

All increasing index tuples of length k from 1:n, in lexicographic order.

### get_ga_basis_scalar_dictionary

    get_ga_basis_scalar_dictionary(x, factor = 1) -> Dict{Vector{Int}, Float64}

Coordinates of a blade or bivector in the exterior algebra: `[1, 3] => 2.5` is the term `2.5 e₁ ∧ e₃`. Terms that are negligible
against the weight are left out. The inverse is `subspace_from_blade_terms`.

### to_ga_text

    to_ga_text(blade, labels = 1:n)
    to_ga_text(space, v, labels = 1:n)

Text such as `2 <1,2> - <1,3>` for `2 e₁∧e₂ − e₁∧e₃`.

### to_ga_latex

    to_ga_latex(blade, labels = 1:n)
    to_ga_latex(space, v, labels = 1:n)

As `to_ga_text`, in LaTeX.

### get_cga_vector_eo_scalar

    get_cga_vector_eo_scalar(blade)

Coefficient of `e_o` of a vector of conformal space, with `e_o = ½ (e₋ − e₊)` and `e_∞ = e₋ + e₊`.

### get_cga_vector_ei_scalar

Coefficient of `e_∞` of a vector of conformal space. See `get_cga_vector_eo_scalar`.

### to_cga_epn_text

Text of a conformal blade in the basis `(1, …, p, n)` with `e_p² = 1` and `e_n² = −1`.

### to_cga_epn_latex

LaTeX form of `to_cga_epn_text`.

### to_cga_eoi_text

Text of a conformal blade in the null basis `(1, …, o, ∞)`.

### to_cga_eoi_latex

LaTeX form of `to_cga_eoi_text`.

## src/tolerances.jl

Tolerances used by every space and by the objects built from it, and the error type of the library.

### GeometryError

    GeometryError(msg)

Raised when the arguments are well formed but the requested geometric object does not exist, for example the
inverse of a null blade, the reflection in a null vector or the logarithm of a map outside the image of `exp`.
Arguments of a wrong size or value raise `DimensionMismatch` or `ArgumentError` instead.

### NumericalLinearAlgebraTolerances

    NumericalLinearAlgebraTolerances(; dimensions = 1, zero = 1e-12, geometric = 1e-9,
                                       equivalence = 1e-10, convergence = 1e-13, rank = 1e-10)

Tolerances for the numerical decisions of the library. The alias is `Tolerances`.

| Field | Used for |
|:------|:---------|
| `zero` | exact-zero tests (zero vectors, zero weights, zero pivots) |
| `geometric` | frames that agree; tests for span, containment and isoclinic subspaces |
| `equivalence` | clusters of eigenvalues, relative skew symmetry, null vectors, validity |
| `convergence` | stopping tests of Newton and Karcher iterations |
| `rank` | cut-offs of singular values and pseudo-inverses |
| `dimensions` | the dimension that the set was built for |

Short name of `NumericalLinearAlgebraTolerances`.

### Tolerances

Same function as above.

### set_dimensions

    set_dimensions(tolerances, n)

The same tolerances for another dimension.

### make_tolerances

    make_tolerances(n, tolerances)

Tolerances for dimension `n`. `tolerances` is `nothing` (defaults), a number (the `zero` tolerance) or a
`Tolerances` object. Every space constructor accepts these three forms.

### metric_check_tolerance

    metric_check_tolerance(tolerances, n = tolerances.dimensions)

Relative tolerance of the tests that compare Gram matrices: the larger of the geometric tolerance and a
multiple of the rounding error of a dot product of length `n`.

## Other names

- `BladeTerms` = `Dict{Vector{Int64}, Float64}`
- `CanonicalBivector` = `CanonicalBivector`
- `CanonicalSimilitude` = `CanonicalSimilitude`
- `CanonicalSubspace` = `CanonicalSubspace`
- `EuclideanBivector` = `EuclideanBivector`
- `EuclideanSimilitude` = `EuclideanSimilitude`
- `EuclideanSubspace` = `EuclideanSubspace`
- `GrassmannBivector` = `GrassmannBivector`
- `GrassmannSimilitude` = `GrassmannSimilitude`
- `GrassmannSubspace` = `GrassmannSubspace`
- `SylvesterBivector` = `SylvesterBivector`
- `SylvesterSimilitude` = `SylvesterSimilitude`
- `SylvesterSubspace` = `SylvesterSubspace`
- `WittBivector` = `WittBivector`
- `WittSimilitude` = `WittSimilitude`
- `WittSubspace` = `WittSubspace`
