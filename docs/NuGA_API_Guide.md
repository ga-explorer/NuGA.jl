# NuGA.jl API Guide

This guide explains how the package is built and how to use it, part by part. Three other texts complete it:

- [`reference/`](reference/): every public name with its docstring, one file for each module. In the REPL, `?name` shows the same text.
- [`NuGA_Math_Guide.html`](NuGA_Math_Guide.html) (source: [`.adoc`](NuGA_Math_Guide.adoc)): the mathematics and the algorithms.
- [`../PORTING_NOTES.md`](../PORTING_NOTES.md): how the names and conventions relate to NuGA.NET and NuGApy.

The code blocks of this guide form one program and run in the tests. A comment `# → value` states the result of a line, with rounded numbers.

**Contents**

1. [Overview](#1-overview)
2. [Conventions](#2-conventions)
3. [Spaces](#3-spaces)
4. [Blades](#4-blades)
5. [Bivectors](#5-bivectors)
6. [Similitudes](#6-similitudes)
7. [Coordinate changes and text output](#7-coordinate-changes-and-text-output)
8. [Tolerances, errors and warnings](#8-tolerances-errors-and-warnings)
9. [Affine subspaces](#9-affine-subspaces)
10. [Projective geometry (PGA)](#10-projective-geometry-pga)
11. [Conformal geometry (CGA)](#11-conformal-geometry-cga)
12. [Multivectors](#12-multivectors)
13. [Quaternions, dual quaternions and linear maps](#13-quaternions-dual-quaternions-and-linear-maps)
14. [Symmetry](#14-symmetry)
15. [Signals](#15-signals)
16. [Geometric calculus and fits](#16-geometric-calculus-and-fits)
17. [Kalman filters](#17-kalman-filters)
18. [Symmetric systems and polyphase signals](#18-symmetric-systems-and-polyphase-signals)
19. [Validations](#19-validations)
20. [Performance and reproducibility](#20-performance-and-reproducibility)
21. [Linear maps between spaces](#21-linear-maps-between-spaces)
22. [Bilinear forms](#22-bilinear-forms)
23. [Integrals and differential forms](#23-integrals-and-differential-forms)

## 1. Overview

A **space** is ℝⁿ with a symmetric bilinear form `⟨u, v⟩ = uᵀ M v`, the metric. It may be indefinite, degenerate, or not diagonal. A space creates and
interprets three kinds of objects:

| Object | Stored as | Meaning |
|:--|:--|:--|
| [`Subspace`](#4-blades) (blade) | n × k matrix with orthonormal columns, and a weight | `w q₁ ∧ … ∧ q_k`, an oriented subspace with a volume |
| [`Bivector`](#5-bivectors) | skew-symmetric n × n matrix C | generator `L = C M` of an isometry |
| [`Similitude`](#6-similitudes) | n × k matrix of reflection normals, and a scale | `x -> s H(n₁) … H(n_k) x` |

The storage grows with n², not with 2ⁿ, so spaces with hundreds of dimensions are possible.

| Module | Contents | Folder |
|:--|:--|:--|
| `NuGA` | spaces, blades, bivectors, similitudes, coordinate changes | `src/spaces`, `subspaces`, `bivectors`, `similitudes`, `converters` |
| `NuGA.Geometry` | affine subspaces, PGA, CGA | `src/geometry` |
| `NuGA.Outermorphisms` | linear maps between two spaces | `src/outermorphisms` |
| `NuGA.Forms` | bilinear, alternating and differential forms | `src/forms` |
| `NuGA.Algebra` | multivectors with sums of any grades | `src/algebra` |
| `NuGA.LinAlg` | quaternions, dual quaternions, maps given by planes and directions | `src/linalg` |
| `NuGA.Symmetry` | operators on signals that commute with a symmetry group | `src/symmetry` |
| `NuGA.Signals` | polar form, VV convolution, planar spectra | `src/signals` |
| `NuGA.Validations` | accuracy checks against high-precision references | `src/validations` |
| `NuGA.Kernels` | internal numerical kernels | `src/kernels` |

`using NuGA` loads all of them and brings the names of the core into scope. The parts have their own namespaces, because short names such as `point`,
`center` or `project` occur in several of them:

```julia
using NuGA, LinearAlgebra, Random
import NuGA: Algebra, LinAlg, Symmetry, Signals      # use as Algebra.vector(…)
import NuGA.Geometry as G
```

`using NuGA.Geometry` also works. If two such modules define the same name, Julia asks for the qualified form.

## 2. Conventions

- **Vectors** are `AbstractVector`s, and matrices act on column vectors. A list of vectors can be given as a matrix with the vectors as columns, or as
  a vector of vectors. Signals (`NuGA.Signals`, `NuGA.Symmetry`) are the exception: they have one row for each time sample.
- **Indices** start at 1.
- **Order of maps**: `f * g` and `f ∘ g` apply g first. In the list of reflection normals the last one acts first.
- **Angles** are radians. A rotation by a positive angle in the plane `u ∧ v` turns u towards v.
- **Generators**: `exp(b)` of a bivector is the isometry `exp(C M)`. The bivector `u ∧ v` with the weight w turns v towards u for w > 0, so a rotation by
  θ in this plane has the logarithm `−θ u ∧ v`.
- **Objects are immutable.** Every function returns a new object. Do not change the arrays that accessors return.
- **Random numbers**: functions called `random_…` take a generator after the space (or the type) and use `Random.default_rng()` without one.
- **Aliases**: many functions have the name of NuGApy and a short Julia form, for example `ga_reverse(a)` and `~a`, or `get_isometry_matrix(f)` and
  `Matrix(f)`.

| Julia function | Blades | Bivectors | Similitudes |
|:--|:--|:--|:--|
| `a + b`, `a - b`, `-a`, `2a`, `a / 2` | yes, if the sum is a blade | yes | scaling only |
| `a ∧ b` | outer product | | |
| `a ⋅ b` | scalar product of the metric | | |
| `~a` | reverse | | |
| `inv` | inverse blade | | inverse map |
| `f * g`, `f ∘ g` | | | composition |
| `f(x)` | | | image of a vector, blade, bivector or similitude |
| `exp`, `log` | | `exp(b)` | `log(f)` |
| `join`, `intersect`, `symdiff` | span, meet, symmetric difference | | |
| `a ⊆ b`, `v ∈ a` | containment | | |
| `Matrix`, `a[i]`, iteration | frame and its columns | coefficients | matrix of the map |
| `≈` | same blade | same bivector | same map |

## 3. Spaces

| Type | Metric | Create with |
|:--|:--|:--|
| `EuclideanQuadraticSpace` | identity | `EuclideanQuadraticSpace(n)` |
| `GrassmannSpace` | identity; the plain engine without the questions about the metric | `GrassmannSpace(n)` |
| `CanonicalQuadraticSpace` | `diag(η)` with entries 1, −1, 0 | `euclidean(n)`, `minkowski(n)`, `galilean(n)`, `from_signature(p, q, r)` |
| `SylvesterQuadraticSpace` | any symmetric matrix, also singular | `SylvesterQuadraticSpace(M)`, `diagonal_space(d)` |
| `WittQuadraticSpace` | null pairs with `⟨e₁, e₂⟩ = 1`, then the rest of the signature | `WittQuadraticSpace(p, q)` |

The named constructors take a type as an optional first argument: `minkowski(WittQuadraticSpace, 5)`.

```julia
e3 = EuclideanQuadraticSpace(3)
st = minkowski(4)                                    # diag(1, 1, 1, −1)
syl = SylvesterQuadraticSpace([2.0 1 0; 1 -1 0; 0 0 3])
wit = WittQuadraticSpace(3, 1)

signature(syl)                                       # → (2, 1, 0)
metric_matrix(wit)                                   # → [0 1 0 0; 1 0 0 0; 0 0 1 0; 0 0 0 1]
dimensions(st), metric_rank(st), is_degenerate(st)   # → (4, 4, false)
is_minkowski(st), has_minkowski_signature(wit)       # → (true, true)
```

Products of vectors:

```julia
u, v = [1.0, 2, 0, 3], [0.0, 1, 1, 1]
inner_product(st, u, v)                              # → -1.0
norm_squared(st, u)                                  # → -4.0
is_null_vector(st, [1, 0, 0, 1])                     # → true
apply_metric(st, u)                                  # → [1, 2, 0, -3]
get_metric_gram_matrix(st, [u v])                    # → [-4 -1; -1 1]
```

Questions about matrices, and the basic operations of the isometry group:

```julia
L = bivector_isometry_generator_from_coefficients_matrix(st, 0.5 * [0 0 0 1; 0 0 0 0; 0 0 0 0; -1 0 0 0])
is_metric_skew_symmetric(st, L)                      # → true
A = exp_of_isometry_generator(st, L)
A[1, 1], A[1, 4]                                     # → (1.127626, -0.521095)
is_isometry(st, A), is_isometry_in_exp_image(st, A)  # → (true, true)
bivector_isometry_generator_matrix_from_rotor_matrix(st, A) ≈ L    # → true
# The second value is the square of the scale:
is_similarity(st, 3A)                                # → (true, 9.0)
size(get_reflection_normals(st, A))                  # → (4, 2)
```

Frames and linear maps:

```julia
F = [1.0 1; 0 1; 0 0]                                          # two vectors of ℝ³
F' * get_reciprocal_frame(e3, F)                               # → [1 0; 0 1]
R = Matrix(rotation(e3, subspace(e3, F), 0.3))
get_optimal_frame_rotation_matrix(e3, F, R * F) ≈ R            # → true
spaces = get_generalized_eigenspaces(e3, [2.0 1 0; 0 2 0; 0 0 5])
sort([(real(λ), grade(x)) for (λ, x) in spaces])               # → [(2.0, 2), (5.0, 1)]
```

Fits to points: `subspace_from_points` (through the origin), `get_affine_flat_attitude_center`, `get_affine_flat_normal_distance`, and
`get_subspace_sphere`, the sphere through given points:

```julia
direction, center, radius = get_subspace_sphere(e3, [[2, 0, 1], [0, 2, 1], [-2, 0, 1]])
center                                               # → [0, 0, 1]
radius                                               # → 2.0
```

## 4. Blades

`subspace(space, B, w)` is the blade `w b₁ ∧ b₂ ∧ …` of the columns of B. The columns are orthonormalised, and the weight takes up their volume.

```julia
plane = subspace(e3, [1.0 1; 0 1; 0 0])
grade(plane), weight(plane)                          # → (2, 1.0)
x = vector(e3, 0, 0, 2)
volume = plane ∧ x
grade(volume), weight(volume)                        # → (3, 2.0)
to_ga_text(volume)                                   # → "2 <1,2,3>"
to_vector(hodge_dual(plane))                         # → [0, 0, 1]
```

Other factories: `scalar`, `pseudoscalar`, `basis_subspace(space, i, j, …)`, `basis_subspaces`, `subspace_from_blade_terms`, `hyperplane_from_normal`,
`random_subspace`.

**Dependent vectors.** `subspace` returns their span, a blade of smaller grade. `∧` returns the zero blade.

**Comparisons**

| Function | True for |
|:--|:--|
| `is_same_span(a, b)` | the same subspace, with any orientation and weight |
| `is_same_oriented_span(a, b)` | … and the same orientation |
| `is_same_subspace(a, b)`, `a ≈ b` | … and the same weight: equal as multivectors |
| `is_same_unoriented_subspace(a, b)` | equal up to the sign |
| `a ⊆ b`, `contains(b, a)`, `v ∈ a` | containment |
| `is_orthogonal_to(a, b)`, `is_isoclinic_to(a, b)` | orthogonal in the metric; all principal angles equal |

**Products of the metric.** The names follow NuGApy; `ga_` marks the products of geometric algebra.

| Function | Alias | Result |
|:--|:--|:--|
| `outer_product(a, b)` | `a ∧ b`, `ga_op` | `a ∧ b` |
| `inner_product(a, b)` | `a ⋅ b` | the number in the geometric product a b: `(−1)^(k(k−1)/2)` times the determinant of the Gram matrix |
| `ga_sp(a, b)` | | the same as a blade of grade 0 |
| `left_contraction(a, b)` | `ga_lcp` | `a ⌋ b` |
| `right_contraction(a, b)` | `ga_rcp` | `a ⌊ b` |
| `symmetric_inner_product(a, b)` | `ga_fdp` | the contraction that lowers the larger grade |
| `ga_reverse`, `ga_inverse` | `~a`, `inv(a)` | reverse and inverse |
| `ga_grade_involution`, `ga_clifford_conjugate`, `ga_hermitian_conjugate` | | involutions |
| `hodge_dual`, `ga_dual`, `ga_undual` | | duals; `ga_dual` needs a metric that is not degenerate |

```julia
a, b = subspace(st, [1.0 0; 0 1; 0 0; 0 2]), vector(st, 1, 1, 0, 0)
to_vector(left_contraction(b, a))                    # → [-1, 1, 0, 2]
inner_product(a, a), magnitude_squared(a)            # → (3.0, -3.0)
is_null(subspace(st, [1, 0, 0, 1]))                  # → true
inv(a) ⋅ a                                           # → 1.0
```

**Subspaces.** `project_vector`, `reject_vector`, `project_subspace`, `reject_subspace`, `reflect_vector`, `reflect_subspace`, `join`, `meet`,
`symmetric_difference`, `complement`, `decompose`, `factor_out`:

```julia
p = project_vector(a, [1.0, 1, 1, 1])
p ∈ a, p + reject_vector(a, [1.0, 1, 1, 1]) ≈ ones(4)          # → (true, true)
s, t = basis_subspace(e3, 1, 2), basis_subspace(e3, 2, 3)
is_same_span(meet(s, t), basis_subspace(e3, 2))                # → true
grade(join(s, t)), grade(symdiff(s, t))                        # → (3, 2)
```

**Angles and distances** between subspaces are Euclidean: `get_principal_angles`, `get_geodesic_distance`, `get_chordal_distance`, `get_gap_distance`,
`slerp`, `get_karcher_mean`.

```julia
tilted = map_subspace(rotation(e3, t, 0.4), s)
get_principal_angles(s, tilted)                                # → [0.0, 0.4]
get_principal_angles(s, slerp(s, tilted, 0.25))                # → [0.0, 0.1]
```

**Least squares in a subspace**: `solve_constrained_least_squares(a, A, b)` minimises `‖A x − b‖` for x in the subspace.

## 5. Bivectors

A bivector has the coefficients `B = Σ C[i, j] eᵢ ∧ eⱼ` (i < j) and the generator `L = C M`, which acts on vectors.

```julia
e4 = EuclideanQuadraticSpace(4)
c = zeros(4, 4); c[1, 2], c[3, 4] = 1, 2; c -= c'
biv = bivector(e4, c)
is_simple_blade(biv), pfaffian_value(biv), magnitude(biv)      # → (false, 2.0, 2.236068)
Q = exp_as_matrix(biv)
Q'Q ≈ I                                                        # → true
length(decompose_to_blades(biv))                               # → 2
```

| Create from | Function |
|:--|:--|
| a skew-symmetric matrix | `bivector(space, C)` |
| two vectors | `bivector_from_outer_product(space, u, v)` |
| blades | `bivector_from_subspace(space, a)`, `bivector_from_subspace_sum(space, a, b, …)` |
| a generator or an isometry | `bivector_from_isometry_generator_matrix`, `bivector_from_rotor_matrix` |

**Exponentials.** `exp(b)` returns a `Similitude`, `exp_as_matrix(b)` a matrix. For one vector `apply_exponential(b, t, v)` computes `exp(t L) v` without the
matrix, and `apply_exponential_via_krylov(b, v, t, m)` is the cheapest choice in large spaces. `get_cayley_transform_rotor` is a rational alternative.

**Lie algebra**: `commutator`, `killing_form`, `bch_combinator`, `slerp`.

```julia
b12 = bivector_from_outer_product(e3, [1, 0, 0], [0, 1, 0])
b23 = bivector_from_outer_product(e3, [0, 1, 0], [0, 0, 1])
coefficients_matrix(commutator(b12, b23))                      # → [0 0 1; 0 0 0; -1 0 0]
killing_form(b12, b12)                                         # → -2.0
v4 = [1.0, 0, 0, 0]
apply_exponential(biv, 0.5, v4) ≈ exp_as_matrix(0.5 * biv) * v4    # → true
```

**Decompositions**: `decompose_to_blades` gives commuting planes whose sum is the bivector. A bivector of an indefinite metric with complex eigenvalues has no
such decomposition; the planes then only have the right sum, and a warning is logged.

## 6. Similitudes

A similitude is a scale and a list of reflection normals. Rotations have an even number of normals.

```julia
r1 = rotation(e3, basis_subspace(e3, 1, 2), π / 2)             # e₁ to e₂
r2 = rotation(e3, basis_subspace(e3, 2, 3), π / 2)             # e₂ to e₃
r1([1, 0, 0])                                                  # → [0, 1, 0]
(r2 * r1)([1, 0, 0])                                           # → [0, 0, 1]
get_primary_rotation_angle(r1), is_rotation(r1)                # → (1.570796, true)
s2 = similitude(e3, [1.0, 0, 0], 2.0)                          # 2 · reflection in the plane x = 0
s2([1, 1, 0])                                                  # → [-2, 2, 0]
scaling_factor(inv(s2))                                        # → 0.5
```

| Create from | Function |
|:--|:--|
| normals | `similitude(space, normals, scale)`; one normal is the reflection in a hyperplane |
| blades | `reflection(space, blade)`, which keeps the vectors of the blade and reverses those orthogonal to it; `composite_reflection` |
| planes and angles | `rotation(space, plane, θ)`, `composite_rotation(space, (plane, θ), …)` |
| a bivector | `exp(b)`, `similitude_from_bivector(space, b, scale)` |
| a matrix | `similitude_from_isometry_matrix(space, A)`, `similitude_from_similarity_matrix(space, A)` |
| random numbers | `random_similitude(space, rng, k, scale)` |

A similitude maps vectors, matrices of vectors, blades, bivectors and other similitudes: `f(x)`, or `map_vector`, `map_column_vectors`, `map_subspace`,
`map_bivector`, `map_similitude`.

```julia
boost = exp(0.5 * bivector_from_outer_product(st, [1, 0, 0, 0], [0, 0, 0, 1]))
Matrix(boost)[1, 1]                                            # → 1.127626
boost(a) ≈ map_using(a, Matrix(boost))                         # → true
log(boost) ≈ 0.5 * bivector_from_outer_product(st, [1, 0, 0, 0], [0, 0, 0, 1])    # → true
similitude_from_isometry_matrix(st, Matrix(boost)) ≈ boost     # → true
```

`log` exists if the isometry is the exponential of a bivector; ask `has_bivector_logarithm(f)` first. `get_isometry_matrix(f)` is the map without the
scale and `get_similarity_matrix(f)` the whole map, which `Matrix(f)` also returns. After many
compositions, `similitude_from_similarity_matrix(space, Matrix(f))` finds the shortest list of normals for the same map.

## 7. Coordinate changes and text output

Every space knows its `canonical_space` and the maps to it. `map_to_canonical` and `map_from_canonical` map vectors and columns;
`map_operator_…`, `map_bivector_…` and `map_bilinear_form_…` map matrices of these kinds.

```julia
y = map_to_canonical(syl, [1.0, 1, 1])
norm_squared(canonical_space(syl), y), norm_squared(syl, [1, 1, 1])    # → (6.0, 6.0)
to_sylvester_space(wit) isa SylvesterQuadraticSpace                    # → true
```

A `SpaceConverter` maps between any two spaces with matching metrics: `witt_to_canonical(p, q)`, `symmetric_to_inertia(space)`,
`symmetric_to_diagonal(space)`, `symmetric_to_euclidean(space)`. Use `to_target` and `to_source` for vectors and blades, and `map_transformation_to_target` for
maps.

```julia
con = witt_to_canonical(3, 1)
to_target(con, [1.0, 0, 0, 0])                                 # → [0.707107, 0, 0, 0.707107]
```

`to_ga_text` and `to_ga_latex` write blades in the basis of the space. `to_cga_epn_text` and `to_cga_eoi_text` use the names of conformal geometry.

```julia
to_ga_text(vector(st, 1, 2, 0, -1))                            # → "<1> + 2 <2> - <4>"
to_cga_eoi_text(G.point(G.CanonicalCGaGeometricSpace(3), [1, 2, 3]))    # → "<1> + 2 <2> + 3 <3> + <o> + 7 <∞>"
```

## 8. Tolerances, errors and warnings

Each space has a set of tolerances, which its objects use for all decisions. They are relative wherever the quantity has a size.

| Field | Default | Used for |
|:--|:--|:--|
| `zero` | 1e-12 | null vectors, zero weights |
| `geometric` | 1e-9 | equality, containment, orthogonality of objects |
| `equivalence` | 1e-10 | equality of numbers, eigenvalues |
| `rank` | 1e-10 | rank decisions |
| `convergence` | 1e-13 | iterations |

```julia
loose = EuclideanQuadraticSpace(3, Tolerances(geometric = 1e-4))
[1, 0, 1e-6] ∈ basis_subspace(loose, 1, 2)                     # → true
[1, 0, 1e-6] ∈ basis_subspace(e3, 1, 2)                        # → false
```

| Error | Raised for |
|:--|:--|
| `DimensionMismatch` | wrong numbers of rows, columns or coordinates; objects from spaces of different dimensions |
| `ArgumentError` | other invalid arguments: NaN, a matrix that is not skew-symmetric or not symmetric, an index out of range, different metrics |
| `GeometryError` | valid arguments without a result: the inverse of a null blade, a reflection in a null vector, the logarithm of an isometry without one, a matrix that is not an isometry, a sum that is not a blade |
| `OverflowError` | an exponential outside the range of `Float64` |

```julia
kind_of_error(f) = try f(); nothing catch e; typeof(e) end
kind_of_error(() -> inv(vector(st, 1, 0, 0, 1)))               # → GeometryError
kind_of_error(() -> subspace(e3, [1.0, 2.0]))                  # → DimensionMismatch
kind_of_error(() -> bivector(e3, ones(3, 3)))                  # → ArgumentError
```

Results that exist but have lost accuracy are returned with a warning (`@warn`) of the group `:nuga_accuracy`. The
functions `get_optimal_frame_…` return a Euclidean solution if their iteration in an indefinite metric does not converge; check it with `is_isometry` if this matters.

## 9. Affine subspaces

`AffineSubspace(origin, directions)` is a point, line, plane, … of Euclidean space.

```julia
line = G.affine_subspace_from_points(e3, [[0, 0, 1], [1, 0, 1], [2, 0, 1]], 1)
G.distance(line, [5, 3, 1])                                    # → 3.0
G.project(line, [5, 3, 1])                                     # → [5, 0, 1]
vertical = G.AffineSubspace([1, 0, 0], basis_subspace(e3, 3))
G.origin(intersect(line, vertical))                            # → [1, 0, 1]
intersect(line, G.translate(vertical, [0, 1, 0])) === nothing  # → true
```

Further functions: `project_clamped`, `join`, `hodge_dual` (the normal space), `transform`, `is_parallel_to`, `to_local_coordinates`.

## 10. Projective geometry (PGA)

`PGaGeometricSpace(n)` works in the Galilean space of n + 1 dimensions with `e₀² = 0` last. Flats are represented by the hyperplanes that contain them:
`n + δ e₀` is the hyperplane `n·x + δ = 0`.

| Elements | Motions |
|:--|:--|
| `point`, `hyper_plane`, `line`, `line_from_plucker`, `flat`, `flat_from_points` | `translation`, `reflection`, `point_reflection`, `euclidean_rotation_…`, `screw_motion_3d` |
| `direction`, `ideal_line`, `dual_point`, `dual_line`, … | `motor_to_align_planes`, `motor_look_at_3d`, `motor_interpolate` |
| | `motor_from_bivector`, `bivector_from_motor`, `motor_from_dual_quaternion_3d` |

```julia
pga = G.PGaGeometricSpace(3)
ground = G.hyper_plane(pga, [0, 0, 1], -2)                     # the plane z = 2
up3 = G.translation(pga, [0, 0, 3])
to_vector(up3(ground))                                         # → [0, 0, 1, -5]
half_turn = G.point_reflection(pga, [1, 1, 1])
is_same_span(half_turn(G.point(pga, [0, 0, 0])), G.point(pga, [2, 2, 2]))    # → true

screw = G.screw_motion_3d(pga, [0, 0, 0], [0, 0, 1], π / 2, 2.0)
is_same_span(screw(G.point(pga, [1, 0, 0])), G.point(pga, [0, 1, 2]))        # → true
half = G.motor_interpolate(pga, identity_similitude(base_space(ground)), screw, 0.5)
half * half ≈ screw                                            # → true
```

The versors are ordinary similitudes, so they compose with `*` and map any blade.

## 11. Conformal geometry (CGA)

There are two layouts with the same functions: `CanonicalCGaGeometricSpace(n)` with the basis `(e₁, …, e_n, e₊, e₋)`, and `WittCGaGeometricSpace(n)`
with `(e_o, −e_∞, e₁, …, e_n)`.

A blade can be read in two ways. In the **OPNS** form (outer product null space) it is the wedge of the points it contains. In the **IPNS** form (inner
product null space) it is the dual: a point lies on it if it is orthogonal to it. The prefixes `opns_` and `ipns_` say which form a function creates or
expects.

| Kind | OPNS | Encoder |
|:--|:--|:--|
| direction | `E ∧ e_∞` | `opns_direction(cga, E)` |
| flat | `C ∧ E ∧ e_∞` | `opns_flat(cga, c, E)`, `opns_flat_from_points(cga, points)` |
| tangent | flat element at a point | `opns_tangent(cga, c, E)` |
| round (point pair, circle, sphere) | radius² may be negative | `opns_round(cga, c, E, ρ²)`, `opns_real_round(cga, points)` |

For the IPNS form replace `opns` by `ipns`. IPNS hyperplanes and spheres are vectors: `ipns_hyper_plane(cga, n, δ)` with `n·x = δ`, and
`ipns_hyper_sphere(cga, c, ρ²)`. The direction E is a blade of the Euclidean space `euclidean_space_base(cga)`.

```julia
cga = G.CanonicalCGaGeometricSpace(3)
points = [[1, 0, 0], [0, 1, 0], [-1, 0, 0]]
circle = ∧((G.point(cga, p) for p in points)...)               # through three points
G.get_opns_blade_kind(cga, circle) == G.ROUND                  # → true
G.decode_opns_round_center_and_squared_radius(cga, circle)     # → ([0, 0, 0], 1.0)
G.opns_round_contains_point(cga, circle, [0, -1, 0])           # → true
G.opns_round_distance_to_point(cga, circle, [3, 0, 0])         # → 2.0
```

**Decoding.** `decode_opns_blade` and `decode_ipns_blade` find the kind of a blade and return a `CGaBladeComponents` record with `kind`, `center`,
`squared_radius`, `get_vga_attitude`, `get_vga_normal` and `get_weight`. The functions `decode_opns_round_center`, `decode_ipns_flat_vga_normal`, … return one of
them for a known kind.

```julia
sphere = G.decode_ipns_blade(cga, G.ipns_hyper_sphere(cga, [1, 2, 0], 4))
G.center(sphere)                                               # → [1, 2, 0]
G.squared_radius(sphere), G.signed_radius(sphere)              # → (4.0, 2.0)
flat = G.decode_opns_blade(cga, G.opns_flat_from_points(cga, points))
to_vector(G.get_vga_normal(flat; normalize = true)) ≈ [0, 0, 1] ||
    to_vector(G.get_vga_normal(flat; normalize = true)) ≈ [0, 0, -1]    # → true
```

**Versors**

| Conformal | Euclidean (also in PGA) |
|:--|:--|
| `spherical_inversion`, `circle_reflection`, `circular_rotation` | `translation`, `translation_from_points` |
| `scaling`, `dilation`, `transversion` | `euclidean_rotation`, `euclidean_rotation_around_axis_3d`, … |
| `loxodromic_transformation`, `scaled_rigid_body_motion` | `hyper_plane_reflection`, `point_reflection`, `line_reflection_3d`, `glide_reflection` |
| `euclidean_similitude`, `musical_isomorphism` | `screw_motion_3d`, `motor_from_dual_quaternion_3d` |

```julia
moved = G.translation(cga, [0, 0, 5])(circle)
G.decode_opns_round_center(cga, moved)                         # → [0, 0, 5]
inversion = G.spherical_inversion(cga, zeros(3), 1)
G.decode_ipns_round_center(cga, inversion(G.point(cga, [2, 0, 0])))      # → [0.5, 0, 0]
G.decode_opns_round_squared_radius(cga, G.scaling(cga, 3)(circle))       # → 9.0
```

Conversions between kinds (`opns_round_to_flat`, `ipns_tangent_to_direction`, …) build a blade of another kind with the same centre and attitude, for example
the plane of a circle. `normalize_blade` and its variants set the weight to 1.

## 12. Multivectors

The core works with single blades. `NuGA.Algebra` has sums of any grades in the metric of any space, stored as a dictionary of basis blades.

```julia
ga = euclidean(Algebra.GeometricAlgebra, 3)
ma, mb = Algebra.vector(ga, 1, 2, 0), Algebra.vector(ga, 0, 1, 3)
string(ma * mb)                                                # → "2 + 1*e12 + 3*e13 + 6*e23"
ma ∧ mb ≈ (ma * mb - mb * ma) / 2                              # → true
inv(1 + Algebra.pseudoscalar(ga)) * (1 + Algebra.pseudoscalar(ga)) ≈ 1       # → true
quarter = Algebra.from_angle(Algebra.Rotor, π / 2, mb ∧ ma)    # in this plane, from ma towards mb
Algebra.to_vector(quarter(ma)) ⋅ Algebra.to_vector(ma)         # → 0.0
```

| Products | Unary functions |
|:--|:--|
| `x * y` or `gp`, `x ∧ y` or `op`, `lcp`, `rcp`, `fdp`, `hip`, `sp`, `cp`, `acp` | `~x`, `grade_involution`, `clifford_conjugate`, `inv`, `dual`, `undual`, `exp`, `log` |
| `egp`, `elcp`, …: the same in the Euclidean metric | `grade(x, k)`, `even_part`, `scalar_part`, `norm_squared`, `enorm` |

Blades, bivectors and similitudes convert both ways, in the coordinates of their space:

```julia
alg = Algebra.GeometricAlgebra(WittQuadraticSpace(2, 1))
string(Algebra.blade_term(alg, 1) * Algebra.blade_term(alg, 2))         # → "1 + 1*e12"
rng = MersenneTwister(1)
sp3 = WittQuadraticSpace(2, 1)
blade, turn = random_subspace(sp3, 2, rng), random_similitude(sp3, rng, 2)
versor = Algebra.from_similitude(turn, alg)
image = versor * Algebra.from_subspace(blade, alg) * inv(versor)
Algebra.to_subspace(Algebra.grade(image, 2), sp3) ≈ turn(blade)         # → true
```

The module also has linear maps on multivectors (`Outermorphism`, `Versor`, `Rotor`, `Reflector`, `Projector`), frames (`VectorFrame`, `gram_schmidt`),
the invariant planes of bivectors, a `ConformalSpace` on multivectors, and named bases for text output:

```julia
specs = Algebra.cga_specs(5)
Algebra.to_text(specs, G.point(cga, [1, 2, 3]), 1e-12)         # → "<o> + <1> + 2 <2> + 3 <3> + 7 <∞>"
```

The number of terms can grow to 2ⁿ, so use this module for up to about 12 dimensions, or for sparse elements.

## 13. Quaternions, dual quaternions and linear maps

```julia
import NuGA.LinAlg: Quaternion, DualQuaternion
q = LinAlg.from_axis_angle(Quaternion, [0, 0, 1], π / 2)
LinAlg.rotate(q, [1, 0, 0])                                    # → [0, 1, 0]
start, stop = one(DualQuaternion), LinAlg.motion([0, 0, 2], q)     # a rotation, then a translation
middle = LinAlg.sclerp(start, stop, 0.5)                       # half of the screw motion
LinAlg.transform_points(middle, [1, 0, 0])                     # → [0.707107, 0.707107, 1]
screw_data = LinAlg.screw_parameters(stop)
screw_data.angle, screw_data.pitch                             # → (1.570796, 1.273240)
```

- **Order.** Quaternions keep the convention of the C# library, with the vector part `−sin(θ/2) n`, so `a * b` rotates with a first. Dual quaternions use
  the usual sign, and `f * g` moves with g first. `then(a, b, …)` applies its arguments from left to right for both.
- **Points, lines and planes** are dual quaternions: `dual_point`, `line_through`, `dual_line`, `dual_plane`, with `join_points`, `meet_planes`,
  `meet_line_plane`, `distance_line_line`, … The plane `dual_plane(n, d)` is `n·x + d = 0`.
- **Maps by planes and directions** (`PlanarRotation`, `HyperplaneReflection`, `DirectionalScaling`) act in O(n). `rotations_of(M)`,
  `reflections_of(M)` and `scalings_of(M)` factor a matrix into them.

```julia
turn4 = LinAlg.PlanarRotation([1, 0, 0, 0], [0, 1, 0, 0], π / 2)
turn4([1, 0, 5, 0])                                            # → [0, 1, 5, 0]
factors = LinAlg.rotations_of(Matrix(rotation(e4, basis_subspace(e4, 1, 3), 0.7)))
Matrix(factors) ≈ Matrix(rotation(e4, basis_subspace(e4, 1, 3), 0.7))    # → true
```

## 14. Symmetry

`NuGA.Symmetry` treats linear operators on vector-valued signals, such as the currents of a three-phase system, that commute with a symmetry group. A signal
is a T × n matrix: one row for each sample, one column for each channel.

```julia
T = 12
signal = [cos(2π * k / T - 2π * i / 3) for k in 0:T-1, i in 0:2]    # a balanced three-phase signal
X = Symmetry.joint_dft(signal)                                 # sequence index × harmonic
sort([(i[1] - 1, i[2] - 1) for i in findall(>(1e-9) ∘ abs, X)])     # → [(1, 11), (2, 1)]

z = [2.0 0.5 0.4; 0.4 2.0 0.5; 0.5 0.4 2.2]                    # an almost balanced impedance
group = Symmetry.cyclic_channel_shift(3)
Symmetry.project(z, group)[1, :]                               # → [2.066667, 0.5, 0.4]
Symmetry.rho(z, group)                                         # → 0.043505
Symmetry.commutant_dimension(group)                            # → 3
```

| Topic | Names |
|:--|:--|
| groups | `cyclic_channel_shift`, `cyclic_phase_shift`, `quarter_turn`, `special_orthogonal`, `dihedral`, `quaternion_group`, `time_shift`, `FiniteMatrixGroup`, … |
| operator classes | `OperatorClass`, `commutant_basis`, `average`, `rho`, `nested_residual`, `classify`, `is_member` |
| transforms | `SequenceTransform` (symmetrical components), `ClarkeTransform`, `joint_dft`, `dft`, `DftCartanStructure` |
| operators | `CirculantOperator`, `ConvolutionOperator`, `RotatingFrameOperator`, `SteeredConvolution` |
| signals | `polarization`, `PolarizedHarmonicSpectrum`, `stft`, `analytic_signal`, `instantaneous_symmetrical_components` |
| passivity | `is_passive`, `certify_passivity`, `BalancedStability` |

Operators are functions, `op(x)`. Options are symbols, such as `:abc` and `:acb` for the phase order.

```julia
circulant = Symmetry.CirculantOperator([2.0, 0.5, 0.4])
Symmetry.is_member(Symmetry.OperatorClass(group), real(Matrix(circulant)))    # → true
ellipse = Symmetry.polarization([3.0, 2.0im])                  # Re(z e^{iθ}) = (3 cos θ, −2 sin θ)
abs(Symmetry.semi_major(ellipse)), abs(Symmetry.semi_minor(ellipse))     # → (3.0, 2.0)
```

## 15. Signals

`NuGA.Signals` implements the polar form of vector-valued signals: each sample x defines the similitude `|x| R_x` that takes a reference axis to x. The VV
convolution uses it as the product of a signal with an impulse response.

```julia
samples = [3.0 4 0; 0 0 2; 1 0 0]
polar = Signals.polar_decomposition(samples)
polar.magnitudes                                               # → [5, 2, 1]
polar.angles                                                   # → [0.927295, 1.570796, 0]
response = [1.0 0 0; 0.5 0 0]                                  # along the reference axis: an ordinary filter
Signals.vv_convolve(samples, response).y                       # → [3 4 0; 1.5 2 2; 1 0 1]
```

`planar_spectra` and `planar_spectra_dft` are Fourier transforms in a set of orthogonal planes, for example those that `invariant_planes(b)` finds for a
bivector.

## 16. Geometric calculus and fits

`NuGA.Calculus` differentiates functions of multivectors, and of vectors, bivectors, blades and similitudes in all space families. You write the function with the
usual functions and operators. First derivatives are exact up to rounding, and there is no step size to choose.

```julia
using NuGA.Calculus, NuGA.Estimation
x, a = Algebra.vector(ga, 1, 2, 2), Algebra.vector(ga, 0, 1, 0)
string(differential(y -> y * y, x, a))                         # → "4"
string(vector_derivative(y -> y, x))                           # → "3"
corner = [1.0, 2, 3]
b = bivector_from_outer_product(e3, [1, 0, 0], [0, 0, 1])
differential(b -> map_vector(exp(b), corner), 0.5 * b, b)      # → [2.153322, 0, -2.315859]
```

| Topic | Names |
|:--|:--|
| numbers with derivatives | `ScalarJet`, `scalar_variable`, `scalar_from_rates`, `value`, `derivative` |
| functions of multivectors | `differential`, `gradient`, `vector_derivative`, `divergence`, `curl`, `laplacian`, `adjoint_derivative`, `higher_differential` |
| functions of objects of a space | `differential`, `gradient`, `jacobian`, `second_differential`; the argument is a `VectorTangent`, `BivectorTangent`, `SubspaceTangent` or `SimilitudeTangent` |
| shortest paths of subspaces | `geodesic_logarithm`, `geodesic_exponential`, `parallel_transport`, `sectional_curvature` |
| curved surfaces | `manifold_from_parametrization`, `manifold_from_equations`, `at`, `principal_curvatures`, `scalar_curvature` |
| PGA and CGA with rates | `GeometryCalculus`, `get_velocity`, `decode_motion` |
| fits | `fit_flat`, `fit_round`, `TransformationFit` with `fit_points`, `fit_lines`, `fit_planes`, `fit_spheres`; `least_squares` |

## 17. Kalman filters

`NuGA.Filtering` estimates moving objects from measurements with errors. The error of a motor is a bivector, so every estimate is again a motor.

| State | Filter |
|:--|:--|
| vector with linear functions; exact measurements and an unknown start are allowed | `LinearKalmanFilter` |
| rotation, rigid motion or similarity, from points, directions, lines, planes, spheres or poses | `KalmanFilter` with `MotorStates` and `MotorMeasurements` |
| rotation, velocity, position, landmarks and sensor errors of a body with an inertial sensor | `InertialFilter` |
| subspace that turns; circle or sphere | `KalmanFilter` with `SubspaceMotionStates` or `RoundStates` |
| your own state and functions | `KalmanFilter` with `VectorStates`, `VersorStates`, `SubspaceStates`, `ProductStates` |

```julia
using NuGA.Filtering
walk = LinearKalmanFilter([0.0, 0.0], unknown_covariance(2))
update!(walk, [3.0], [1.0 0], 1.0)
predict!(walk, [1 0.1; 0 1], 0.0)
update!(walk, [3.2], [1.0 0], 1.0)
walk.mean                                                      # → [3.2, 2]

poses = MotorStates(pga)
body = KalmanFilter(Gaussian(poses, G.translation(pga, zeros(3)), covariance_of(poses; linear = 1.0, angular = 0.7)))
marks = [4.0 0 0 -3; 0 5 0 2; 0 0 3 1]                         # known points of the world
update!(body, measured_points(MotorMeasurements(poses), marks, marks .- [1, 0, 0], 0.01)).is_accepted            # → true
```

The modes of `KalmanFilter` are `:iterated` (the default), `:single_step`, `:invariant`, `:unscented` and `:quadrature`. `smooth` gives the estimates of all times with all
measurements. `steady_state(FilterStep(f, q, h, r))` solves the Riccati equation, `observability` says how well each state is seen, and `simulate` and `check_consistency`
test whether the errors of a filter have the covariance that it reports. [`examples/10_kalman_filters.jl`](../examples/10_kalman_filters.jl) shows them together.

**Wrong measurements.** With `loss = HuberLoss()` or `loss = StudentTLoss()`, a filter gives wrong measurements a small weight. Each object of a measurement, such as one
marker, has its own weight. For plain numbers, `group_size` says how many in a row belong together. `HuberLoss` limits the influence of a wrong measurement, and with
`StudentTLoss` a very distant one has almost none. A gate and a loss together are not allowed.

**Unknown noise.** A `NoiseEstimate` takes the place of a noise covariance, and the filter improves it with each measurement. The structure is `:full`, `:diagonal`, `:scale` or
a symmetry group. For recorded data, `fit_noise` finds the noise with the largest likelihood. A first guess that is much too small needs many measurements to grow, so
start with a value that is too large.

```julia
# Two sensors measure the same number. One value of the third sample is wrong.
samples = [[5.1, 4.9], [5.0, 5.1], [4.9, 9.0], [5.1, 5.0], [4.9, 5.1], [5.0, 4.9]]
guess = NoiseEstimate(2, 1.0; structure = :scale)              # one unknown variance for both
function run_all()
    f = LinearKalmanFilter([0.0], unknown_covariance(1))
    foreach(z -> update!(f, z, [1.0; 1.0;;], guess; loss = StudentTLoss(), group_size = 1), samples)
    return f
end
fit = fit_noise(run_all, [guess])
fit.is_converged                                               # → true
fit.filter.mean                                                # → [5.00345]
sqrt(noise_matrix(guess)[1])                                   # → 0.119645
```

`SymmetricKalmanFilter` and `RotatingFrameFilter` need known noise. `PolyphaseTracker` with unknown frequencies estimates it only with `fit_noise`.

## 18. Symmetric systems and polyphase signals

If a system does not change when its channels change places, its filters, covariances and stability tests split into small independent parts, the modes of the symmetry group.

| Task | Names |
|:--|:--|
| modes of any group | `Symmetry.ModeDecomposition`, `Symmetry.blocks`, `Symmetry.projector` |
| filter and steady state with one small problem for each mode | `SymmetricKalmanFilter`, `symmetric_steady_state` |
| the symmetry of a covariance | `symmetry_shares`, `symmetry_test`, `estimate_symmetric_covariance`, `averaged_filter_report` |
| sequences, harmonics and frequencies of a polyphase signal | `PolyphaseTracker`, `UncertainEllipse` |
| systems that are constant in a turning frame | `RotatingFrameFilter` |
| Wiener filters, and the frequency response of a Kalman filter | `wiener_filter`, `SteadyResponse` |
| passivity and the safe unbalance | `Symmetry.StateSpaceModel`, `Symmetry.StabilityMargin` |

```julia
cells = Symmetry.ModeDecomposition(Symmetry.dihedral(6))
length(cells.modes)                                            # → 4
Symmetry.StabilityMargin([-1.0 20; 0 -1]).modes[1].margin      # → 0.049876
```

## 19. Validations

The validations compare results with references in `BigFloat` arithmetic and check identities, for random objects in many spaces.

```julia
using NuGA.Validations
length(validation_names())                                     # → 29
results = run_validations("witt-space"; trials = 2, max_dimensions = 3)
all(passed, results)                                           # → true
```

Each result is a `BenchmarkResult` with statistics of the relative error; printing it gives one line. From a shell:

```
julia --project=. bin/validate.jl witt-space --trials 100 --min 2 --max 6
julia --project=. bin/validate.jl all --trials 20
```

The names are `grassmann-`, `euclidean-`, `canonical-`, `sylvester-` and `witt-` with `space`, `subspace`, `bivector` and `similitude`, then
`cross-representation`, `robustness`, `large-dimensions`, `pga`, `cga`, `algebra`, `linalg`, `signals` and `symmetry`. The program ends with exit code 1 if a
check fails. To write your own check, see `Check` and `test_spaces` in the [reference](reference/validations.md).

## 20. Performance and reproducibility

- Create a space once and reuse it. Types are concrete, so loops over blades and similitudes compile to specialised code.
- To map many vectors, use a matrix of columns: `f(X)` or `map_column_vectors(f, X)`. If speed matters more than the last digits, compute `Matrix(f)` once
  and multiply.
- For the exponential of one vector in a large space use `apply_exponential_via_krylov`.
- In CGA, decode once with `decode_opns_blade` and read the record, instead of calling several `decode_opns_…` functions.
- Blades cache their Gram matrix and bivectors their planes at the first use. The cached value does not depend on who computes it, so threads may share
  objects.
- Inner products and the application of reflections use error-free transformations and a fixed order of summation, so they do not depend on the BLAS
  library. Decompositions come from LAPACK: singular vectors and eigenvectors can differ between machines by a sign or a rotation inside a repeated eigenspace.
  Compare subspaces, not basis columns.
- `Random.seed!` or an explicit generator makes random objects repeatable for one version of Julia.

## 21. Linear maps between spaces

`NuGA.Outermorphisms` has the type `Outermorphism`, a linear map `x ↦ A x` between two quadratic spaces. It maps blades with `f(a ∧ b) = f(a) ∧ f(b)`. Use it for maps between
spaces of different dimensions or metrics, and for maps that are not similitudes. For rotations and motors, `Similitude` is more accurate and has more functions.

```julia
using NuGA.Outermorphisms
input, output = from_signature(3, 1), EuclideanQuadraticSpace(3)
f = Outermorphisms.Outermorphism(input, output, [1 0 0 1; 0 2 0 0; 0 0 1 1])
f([1, 2, 3, 4])                                                # → [5, 4, 7]
rank(f), grade(kernel(f))                                      # → (3, 1)
inner_product(output, f([1, 2, 3, 4]), [1, -1, 2])             # → 15
inner_product(input, [1, 2, 3, 4], adjoint(f)([1, -1, 2]))     # → 15

stretch = Outermorphisms.Outermorphism(EuclideanQuadraticSpace(2), [1.2 0.5; 0 0.9])
singular_value_decomposition(stretch).singular_values          # → [1.3709, 0.7878]
is_rotation(polar_decomposition(stretch).isometry)             # → true
tr(log(stretch)), log(det(stretch))                            # → (0.07696, 0.07696)
```

| Topic | Names |
|:--|:--|
| constructors | `Outermorphism`, `from_images`, `from_frames`, `from_similitude`, `from_bivector`, `identity_outermorphism`, `scaling_outermorphism`, `coordinate_selection`, `coordinate_embedding`, `subspace_embedding`, `change_of_coordinates`, `direct_sum` |
| reflections and projections | `hyperplane_reflection`, `hyperplane_projection`, `subspace_reflection`, `subspace_projection`, `subspace_rejection` |
| images | `f(x)` for a vector, blade, bivector, multivector or a tangent; `map_hyperplane_normal`, `map_dual_subspace`, `pull_back` |
| operations | `f * g`, `inv`, `f^k`, `transpose`, `adjoint`, `inverse_transpose`, `inverse_adjoint`, `compound_matrix`, `restrict` |
| properties | `rank`, `kernel`, `image`, `det`, `sign_and_log_determinant`, `adjugate`, `volume_factor`, `tr`, `characteristic_coefficients`, `symmetric_part`, `skew_part`, `skew_bivector`, `get_invariant_eigenspaces` |
| classification | `classify`, `is_automorphism`, `is_isometry`, `is_similitude`, `is_rotation`, `is_scaling`, `is_projection`, `is_orthogonal_projection`, `is_involution`, `is_self_adjoint`, `is_skew_adjoint`, `is_normal`, … |
| conversion | `to_similitude`, `try_to_similitude`, `nearest_similitude`, `get_similarity_factor` |
| decompositions | `singular_value_decomposition`, `polar_decomposition`, `pseudoinverse`, `low_rank_approximation`, `condition_number`, `largest_gain`, `smallest_gain`, `distance_to_isometry`, `volume_preserving_part` |
| equations | `f \ y` or `solve`, `solve_least_squares` |
| several maps | `mean_map`, `conjugate_by`, `get_order`, `is_finite_order`, `boost_and_rotation`, `random_outermorphism` |
| flows | `log`, `fractional_power`, `interpolate`; `OuterDerivation` with `exp`, `magnus_exp` (for a derivation that depends on the time), `rate_of`, `commutator`, `generates_isometries` |
| PGA (`NuGA.Geometry`) | `affine_map`, `homography`, `pinhole_camera`, `motor_map`, `map_points`, `map_flat`, `pull_back_flat`, `center`, `linear_part`, `camera_parameters` |
| fits (`NuGA.Estimation`) | `fit_outermorphism`, `fit_projective_map`, `point_covariance`, `subspace_covariance` |

- `to_similitude` also works for a map between two spaces if they have the same metric matrix. Otherwise it throws an error, and `try_to_similitude` returns `nothing`.
- In a space with an indefinite metric, some maps have no singular value decomposition or no polar decomposition. In PGA, whose metric is degenerate, use `linear_part`.
- Not every map has a real logarithm: a reflection has none.
- `NuGA.Algebra` has another type `Outermorphism`, for multivectors of one algebra. Write the name of the module before it if you use both.

[`examples/11_outermorphisms.jl`](../examples/11_outermorphisms.jl) has more examples, with a camera that is found from measured points.

## 22. Bilinear forms

`NuGA.Forms` has the type `BilinearForm`, a number `b(x, y) = xᵀ B y` that is linear in two vectors, such as an inertia, a stiffness, a weight or a power. Its values do not
depend on the metric, so it works in every space, including the one of PGA. The metric matters only for the conversions and the principal axes.

```julia
using NuGA.Forms
floors = EuclideanQuadraticSpace(3)                            # the displacements of a building with three floors
mass = BilinearForm(floors, [20 0 0; 0 20 0; 0 0 15])          # tonnes
stiffness = BilinearForm(floors, [40 -20 0; -20 35 -15; 0 -15 15])    # MN/m
stiffness([1, 0, 0], [0, 1, 0])                                # → -20
is_positive_definite(stiffness)                                # → true
modes = principal_axes(stiffness, mass)                        # K v = λ M v
sqrt.(1000 * modes.values) / 2π                                # → [2.3746, 6.0992, 8.8023]
measured = BilinearForm(floors, [1 0.9 0.2; 0.9 1 0.9; 0.2 0.9 1])
signature(measured)                                            # → (2, 1, 0)
signature(nearest_positive(measured, 0.01))                    # → (3, 0, 0)
```

| Topic | Names |
|:--|:--|
| constructors | `BilinearForm(space, matrix)`, `BilinearForm(space)` for the metric, `BilinearForm(f)` for an operator, `from_bivector(BilinearForm, b)` |
| values | `b(x, y)`, `evaluate_quadratic`, `evaluate_many`, `evaluate_blades`, `compound_matrix` |
| sums and parts | `+`, `-`, `*`, `/`, `transpose`, `symmetric_part`, `skew_part`, `is_symmetric`, `is_skew` |
| rank and signature | `rank`, `is_degenerate`, `radical`, `orthogonal_complement`, `signature`, `is_positive_definite`, `is_positive_semidefinite`, `is_indefinite` |
| conversions | `pull_back(f, b)`, `to_operator`, `to_bivector`, `to_quadratic_space` |
| principal axes | `principal_axes(b)`, `principal_axes(b, m)`, `axes_subspace`, `form_with_values`, `nearest_positive` |

## 23. Integrals and differential forms

An integration domain is an oriented curve, surface or solid in the vectors of a geometric algebra, or a mesh of flat pieces. It is part of `NuGA.Calculus`. A
differential form of `NuGA.Forms` is an alternating form at every point, which such a domain can integrate.

```julia
u1, u2, u3 = Algebra.vectors(ga, [1 0 0; 0 1 0; 0 0 1])
sphere = parametrized_domain((t, p) -> sin(t) * (cos(p) * u1 + sin(p) * u2) + cos(t) * u3, [(0, π), (0, 2π)]; periodic = [false, true])
measure(sphere) / 4π                                           # → 1
moments(cone(sphere, 0 * u1); signed = true).mass              # → 4.18879    # the volume of the ball
peak = integrate_adaptive(x -> exp(-1000 * x[1]^2), curve_domain(t -> t * u1, -1, 2))
peak.value, peak.converged                                     # → (0.05605, true)

area = AlternatingForm(ga, 2, [(1, 2) => 1.0])
area([1, 0, 0], [1, 2, 5])                                     # → 2
force = DifferentialForm(ga, 1, [1 => x -> x[2], 2 => x -> x[1], 3 => -9.81])
path = curve_domain(t -> cos(t) * u1 + sin(t) * u2 + 0.1 * t * u3, 0, π / 4)
integrate(force, path)                                         # → -0.27048    # the work of the force
is_closed(force, [u1, u2 + u3])                                # → true
spin = DifferentialForm(ga, 1, [1 => x -> -x[2] / 2, 2 => x -> x[1] / 2])
half_sphere = parametrized_domain((t, p) -> sin(t) * (cos(p) * u1 + sin(p) * u2) + cos(t) * u3, [(0, π / 2), (0, 2π)]; periodic = [false, true])
integrate(spin, boundary(half_sphere)) / π                     # → 1
integrate(exterior_derivative(spin), half_sphere) / π          # → 1
```

| Topic | Names |
|:--|:--|
| domains | `parametrized_domain`, `curve_domain`, `simplex_domain`, `polyline_domain`, `box_domain`, `mesh_domain`; `+`, `-`, `boundary`, `cone` |
| integrals | `integrate`, `integrate_directed`, `integrate_adaptive`, `integrate_directed_adaptive` |
| sizes and moments | `measure`, `directed_measure`, `moments`, `second_moment_about`, `inertia_form` |
| rules | `gauss_legendre_rule`, `periodic_rule`, `simplex_rule`, `product_rule` |
| alternating forms | `AlternatingForm`, `linear_form`, `coordinate_form`, `volume_form`, `form_from_multivector`; `ω(v, w)`, `∧`, `interior_product`, `pull_back`, `inner_product`, `hodge_dual`, `to_multivector` |
| differential forms | `DifferentialForm`, `form_of_field`, `flux_form`; `ω(x)`, `∧`, `exterior_derivative`, `codifferential`, `laplacian`, `hodge_dual`, `pull_back`, `to_field` |
| closed forms | `is_closed`, `potential` |

- `order` is the number of Gauss nodes for each coordinate, by default 8. A periodic coordinate gets four times as many nodes, at equal distances. A fixed order has no
  error estimate, so use the adaptive functions for peaks and corners.
- The points of a mesh are columns, and the order of the corners gives the orientation.
- The forms also work in a degenerate metric. Only `volume_form`, `form_from_multivector`, `to_multivector`, `inner_product`, `hodge_dual`, `codifferential`,
  `laplacian` and the conversions from and to fields use the metric.
- The operators of `NuGA.Calculus` can be nested, as in `curl(y -> curl(f, y), x)`.

[`examples/13_integrals_and_forms.jl`](../examples/13_integrals_and_forms.jl) has more examples: an induced voltage, a swept area and the inertia of a body.
