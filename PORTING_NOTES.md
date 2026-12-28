# Porting notes

How NuGA.jl relates to NuGApy 0.15.0 (Python) and to the synchronised NuGA.NET (C#). NuGA.jl was written from NuGApy, and from the C# code where the two
differ in scope. It is not a line-by-line translation: the classes and mixins became types and multiple dispatch.

- [Conventions](#conventions)
- [Names](#names)
- [Differences in behaviour](#differences-in-behaviour)
- [What is not included](#what-is-not-included)
- [How the libraries are compared](#how-the-libraries-are-compared)

## Conventions

| | NuGApy | NuGA.jl |
|:--|:--|:--|
| method | `space.rotation(plane, angle)` | `rotation(space, plane, angle)` |
| property | `blade.weight` | `weight(blade)` |
| class method | `Quaternion.from_axis_angle(n, θ)` | `from_axis_angle(Quaternion, n, θ)` |
| constructor function | `PGaGeometricSpace.create(3)` | `PGaGeometricSpace(3)` |
| index | from 0 | from 1 |
| vectors | columns of an array | columns of a matrix, or a vector of vectors |
| signals | T × n | T × n |
| random numbers | `space.random_bivector(rng)` | `random_bivector(space, rng)`, without `rng` the default generator |
| missing result | `None` | `nothing` |
| options | enumerations or strings | symbols, for example `:skip`, `:abc` |

One generic type replaces the classes of each family: `Subspace{S}`, `Bivector{S}` and `Similitude{S}` for a space of type `S`. The old names are aliases, for
example `WittSubspace`.

**Errors**

| NuGApy | NuGA.NET | NuGA.jl |
|:--|:--|:--|
| `ValueError` for a wrong size | `ArgumentException` | `DimensionMismatch` |
| `ValueError` otherwise, `IndexError` | `ArgumentException`, `ArgumentOutOfRangeException` | `ArgumentError` |
| `RuntimeError`, `ZeroDivisionError` | `InvalidOperationException`, `DivideByZeroException` | `GeometryError` |
| `OverflowError` | `OverflowException` | `OverflowError` |
| `NumericalAccuracyWarning` | trace output | `@warn` with the group `:nuga_accuracy` |

## Names

Names are the same as in NuGApy, in snake case, with these exceptions. Many functions also have a short Julia form.

**Core**

| NuGApy | NuGA.jl |
|:--|:--|
| `a ^ b`, `a.ga_op(b)` | `a ∧ b`, `ga_op(a, b)`, `outer_product(a, b)` |
| `a.join(b)`, `a.meet(b)`, `a.contains(b)` | `join(a, b)`, `meet(a, b)` or `intersect(a, b)`, `contains(a, b)` or `b ⊆ a` |
| `a.ga_reverse()`, `a.ga_inverse()` | `~a`, `inv(a)`, and the long names |
| `f * g`, `f.map_vector(v)`, `f.map_subspace(a)` | `f * g`, `f(v)`, `f(a)`, and the long names |
| `f.get_similarity_matrix()` | `Matrix(f)`, and the long name |
| `space.similitude_from_bivector(b)`, `f.get_logarithm_bivector()` | `exp(b)`, `log(f)`, and the long names |
| `CanonicalQuadraticSpace.minkowski(4)` | `minkowski(4)`; other types come first: `minkowski(WittQuadraticSpace, 4)` |
| `SylvesterQuadraticSpace.sylvester(m)` | `SylvesterQuadraticSpace(m)` |
| `f.normalize()` | `normalize_reflections(f)` |
| `WittMetricConverter`, `SymmetricTo…Converter` classes | the type `SpaceConverter` with `witt_to_canonical`, `symmetric_to_inertia`, `symmetric_to_diagonal`, `symmetric_to_euclidean` |

**Geometry**

| NuGApy | NuGA.jl |
|:--|:--|
| `cga.opns_real_round(*points)` with a Euclidean space | `opns_real_round(cga, points)` with a list or a matrix |
| `AffineSubspace.create_from_points` | `affine_subspace_from_points` |
| `line.intersection(other)`, `line.distance_to(x)` | `intersect(line, other)`, `distance(line, x)` |
| `CGaBladeKind.ROUND` | `ROUND` |
| `PolarAngle` | numbers in radians |
| `nuga.geometry.DualQuaternion` | `NuGA.LinAlg.DualQuaternion` |

**Linear algebra and symmetry**

| NuGApy | NuGA.jl |
|:--|:--|
| `Quaternion.between(a, b)` | `from_two_vectors(Quaternion, a, b)` |
| `MapSequence` in `nuga.linalg` | `DirectedMapSequence` |
| `project(a, group)`, `rho(a, group)` | the same; `average(group, a)` is the method of the groups |
| `ConvolutionOperator.from_circulant_kernel`, `.random_equivariant` | `convolution_from_circulant_kernel`, `random_equivariant_convolution` |
| `CirculantOperator.random` | `random_circulant` |
| `RotatingFrameOperator.from_dq_gains`, `.from_multipliers` | `rotating_frame_from_dq_gains`, `rotating_frame_from_multipliers` |
| `to_matrix`, `to_real_matrix` of an operator on signals | `signal_matrix` |
| `DftCartanStructure.projector`, `.generator` | `eigenvalue_projector`, `dft_generator` |
| `DihedralPiece.projector` | `piece_projector` |
| `SpinLift.period`, `.scalar_part` | `spinor_period`, `spinor_scalar_part` |
| `CircularComponent.basis`, `.radius`, `.sense` | `isotropic_vector`, `circle_radius`, `rotation_sense` |
| `polarization_in_plane(z, p, q)` | `polarization(z, p, q)` |
| `PolarizedHarmonicSpectrum.analyze(x)` | `PolarizedHarmonicSpectrum(x)` |
| `SequenceTransform.component`, `.label` | `sequence_component`, `sequence_label` |
| `SpecialUnitaryPolarizationGroup.to_quaternion`, `.from_quaternion` | `operator_to_quaternion`, `operator_from_quaternion` |
| `OperatorClass.contains`, `.random` | `in` or `is_member`, `rand` |

**Calculus and filters**

| NuGApy | NuGA.jl |
|:--|:--|
| `nuga.calculus` and `nuga.calculus.spaces` | one module `NuGA.Calculus`; the type of the argument decides |
| `ScalarJet.from_rates`, `ScalarJet.variable` | `scalar_from_rates`, `scalar_variable` |
| `Rate.coordinates`, `.from_coordinates` | `rate_coordinates`, `rate_from_coordinates` |
| geometry methods with arguments that have rates | the same functions of a `GeometryCalculus(model, directions)` |
| `TransformationFit(...).points(a, b)` | `fit_points(TransformationFit(...), a, b)` |
| `MotorFilter`, `SubspaceMotionFilter`, `RoundFilter` | `KalmanFilter` with the states `MotorStates`, `SubspaceMotionStates`, `RoundStates` |
| `filter.measurements.points(...)` | `measured_points(MotorMeasurements(states), ...)` |
| `filter.update`, `.predict`, `.predict_velocity` | `update!`, `predict!`, `predict_velocity!` |
| `filter.mean`, `.covariance` | `estimate(filter).mean`, `estimate(filter).covariance` |
| `loss.weight`, `.cost`, `.log_density`, `.mean_share` | `loss_weight`, `loss_cost`, `loss_log_density`, `loss_mean_share` |
| `NoiseEstimate.matrix`, `.variance_deviations`, `.through` | `noise_matrix`, `variance_deviations`, `through` |
| `check_consistency(squares, total)` | `check_consistency(squares, degrees_of_freedom)`, for each square |

**Linear maps between spaces**

| NuGApy | NuGA.jl |
|:--|:--|
| `Outermorphism.from_matrix(space, a, output)` | `Outermorphism(space, output, a)`, or `Outermorphism(space, a)` for one space |
| `Outermorphism.from_similitude(f)`, `.from_bivector(b)`, `.from_images(…)`, `.from_frames(…)` | the same names, with the type as the first argument |
| `Outermorphism.identity`, `.scaling` | `identity_outermorphism`, `scaling_outermorphism` |
| the class `OperatorOutermorphism` | the same type `Outermorphism`; a function that needs one space throws an `ArgumentError` for two |
| `f.determinant()`, `f.compose(g)`, `f.power(3)`, `f.inverse()` | `det(f)`, `f * g`, `f^3`, `inv(f)` |
| `f.classify()` with the flags `OutermorphismKind` | `classify(f)`, a list of symbols such as `:isometry` |
| `OuterDerivation.from_matrix(space, a)`, `d.exp(t)` | `OuterDerivation(space, a)`, `exp(d, t)` |
| `ProjectiveMapFit(space, output, loss=…).fit(points, pixels)` | `fit_projective_map(space, output; points = points => pixels, loss = …)` |
| `camera.map_points(x)` | `camera(x)` or `map_points(camera, x)` |
| `ClarkeTransform.get_plane_outermorphism` | `plane_outermorphism` |
| `f.solve(y)`, `f.solve_many(y)` | `f \ y`, or `solve(f, y)`, for a vector or a matrix |
| `Outermorphism.mean(maps, w)`, `.random_with_singular_values(rng, space, s)` | `mean_map(maps; weights = w)`, `random_outermorphism(rng, space, s)` |
| `OuterDerivation.magnus_exp`, `.magnus_exp_of_samples` | `magnus_exp(derivation, start, stop, steps)`, `magnus_exp(times, derivations)` |

**Bilinear forms**

| NuGApy | NuGA.jl |
|:--|:--|
| `BilinearForm.from_matrix(space, b)`, `.from_metric(space)`, `.from_operator(f)` | `BilinearForm(space, b)`, `BilinearForm(space)`, `BilinearForm(f)` |
| `b.quadratic(x)`, `b.pull_back(f)` | `evaluate_quadratic(b, x)`, `pull_back(f, b)` |
| `axes.subspace([0, 1])`, `axes.to_form(values)` | `axes_subspace(axes, 1:2)`, `form_with_values(axes, values)` |

**Integrals and forms**

| NuGApy | NuGA.jl |
|:--|:--|
| `IntegrationDomain.from_parametrization(f, bounds, periodic=…)` | `parametrized_domain(f, bounds; periodic = …)` |
| `.curve`, `.simplex`, `.polyline`, `.box`, `.mesh(ga, points, …)` | `curve_domain`, `simplex_domain`, `polyline_domain`, `box_domain`, `mesh_domain(ga, points, …)` with the points in columns and numbers from 1 |
| `domain.moments(density)`, `moments.inertia(space)` | `moments(domain, density)`, `inertia_form(space, moments)` |
| `QuadratureRule.gauss_legendre(n)`, `.periodic`, `.simplex` | `gauss_legendre_rule(n)`, `periodic_rule`, `simplex_rule` |
| `AlternatingForm.linear`, `.coordinate(ga, 0, 1)`, `.volume`, `.from_multivector` | `linear_form`, `coordinate_form(ga, 1, 2)`, `volume_form`, `form_from_multivector` |
| `form.interior(v)`, `form.pullback(f)` | `interior_product(form, v)`, `pull_back(form, f)` |
| `DifferentialForm.from_components(ga, 1, {0: f, 1: g})` | `DifferentialForm(ga, 1, [1 => f, 2 => g])` |
| `DifferentialForm.from_field`, `.flux`, `form.components(x)` | `form_of_field`, `flux_form`, `components_at(form, x)` |

## Differences in behaviour

- **Reflections of an isometry.** `get_reflection_normals` maps `A − I` to the canonical coordinates, not A. The part of the space that A leaves fixed then stays
  exactly fixed, also in an ill-conditioned Sylvester space. In 12 of 200 random tests of such spaces NuGApy returned two reflections for the
  identity.
- **PGA.** `motor_to_align_planes` accepts normals of any length, and also works in one dimension.
- **Principal angles.** For blades whose span has an indefinite metric, distances such as `get_geodesic_distance` are Euclidean and depend on the
  coordinates, as in NuGApy; the docstrings now say so.
- **Equality.** `==` compares objects by identity of their fields. Use `≈`, or `is_same_subspace` and the related functions, for results of a computation.
- **Quaternions** keep the convention of the C# library in all three languages: the vector part is `−sin(θ/2) n`, and `a * b` rotates with a first.
- Coefficients can differ from those of NuGApy and NuGA.NET in the last digits. Bases of eigenspaces, the signs of singular vectors, and the individual normals
  of a factorisation can differ more; the subspaces and maps they stand for are the same.

## What is not included

- **Rates of the less common versors.** `GeometryCalculus` has translations, rotations, screws, scalings and spherical inversions with rates. The named variants, such as
  `circular_rotation`, `loxodromic_transformation`, `circle_reflection` and `scaled_rigid_body_motion`, take plain numbers only. Compose them from the basic ones to get rates.
- **The accuracy evaluators of NuGApy and NuGA.NET, line by line.** They are about 39,000 lines in Python. `NuGA.Validations` is a new and much
  smaller set of 29 suites for the same families of functions. It has references in `BigFloat` arithmetic, checks of identities, comparisons of the
  metric layouts, ill-conditioned inputs, and large dimensions. It does not have the statistics that compare
  several algorithms for one task, the bit-for-bit comparisons of storage paths, or the benchmark tables of the CGA evaluators.
- **Bit-for-bit agreement.** NuGApy repeats the rounding order of the C# kernels in many places. NuGA.jl does so for inner products, and otherwise
  agrees within the tolerances below.
- The deprecated module `nuga.clifford`, and `SchurReduction`, which only its validations use.
- The plots of the tutorial notebook. The scripts in `examples/` cover the same subjects with text output.

## How the libraries are compared

- `test/fixtures/*.toml` holds random inputs and the results of NuGApy 0.11.0. The scripts `test/fixtures/generate_*.py` wrote them. All parts of the
  package are compared, about 16,000 results, most of them to a relative error of 1e-9 or less.
- `test/fixtures/csharp.toml` holds the reference values that NuGA.NET wrote for the tests of NuGApy (`tests/cross_language`), compared to 1e-10.
- Results that are not unique, such as bases and lists of normals, are compared as subspaces and maps.
