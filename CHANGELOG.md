# Changelog

## 0.15.0

This version has the capabilities of NuGApy 0.15.0 and NuGA.NET 0.15.0.

- **Integrals** in `NuGA.Calculus`: an `IntegrationDomain` is an oriented curve, surface or solid, or a mesh (`curve_domain`, `parametrized_domain`, `simplex_domain`,
  `polyline_domain`, `box_domain`, `mesh_domain`), with `boundary` and `cone`. `integrate`, `integrate_directed`, `measure`, `directed_measure` and `moments` use a
  fixed order, and `integrate_adaptive` and `integrate_directed_adaptive` give an error estimate.
- **`NuGA.Forms`**: `AlternatingForm` with `linear_form`, `coordinate_form`, `volume_form`, `∧`, `interior_product`, `pull_back` and `hodge_dual`, and
  `DifferentialForm` with `exterior_derivative`, `codifferential`, `laplacian`, `pull_back`, `integrate`, `is_closed` and `potential`. `inertia_form` gives the inertia
  of a body as a `BilinearForm`.
- **Nested derivatives**: a function for `differential`, `curl` and the other operators can use these operators itself.
- A new tutorial script, `examples/13_integrals_and_forms.jl`, and new chapters of both guides.

## 0.14.0

This version has the capabilities of NuGApy 0.14.0 and NuGA.NET 0.14.0.

- **`NuGA.Forms`**: `BilinearForm` holds an inertia, a stiffness, a weight or another number that is linear in two vectors, in every space. It has rank, signature, radical,
  values for blades, pull-back, conversions to operators, bivectors and spaces, `principal_axes` (also for `K v = λ M v`) and `nearest_positive`.
- **Equations**: `f \ y` (or `solve`) and `solve_least_squares` are more accurate than an inverse map.
- **Flows that depend on the time**: `magnus_exp`, and `coning_correction = true` for the inertial filter.
- **Uncertainty**: `subspace_covariance` gives the image of a blade under a fitted map or camera with its covariance.
- **Also new**: `mean_map`, `distance_to_isometry`, `smallest_gain`, `condition_number` for a grade, `volume_preserving_part`, `boost_and_rotation`, `get_order`,
  `is_finite_order`, `conjugate_by` and `random_outermorphism`.
- A new tutorial script, `examples/12_bilinear_forms.jl`, and new chapters of both guides.

## 0.13.0

This version has the capabilities of NuGApy 0.13.0 and NuGA.NET 0.13.0. It also has the additions of their version 0.12.0, which was not released for Julia.

- **`NuGA.Outermorphisms`**: `Outermorphism` is a linear map between two quadratic spaces, for vectors, blades, bivectors, multivectors and derivatives. There are
  constructors for similitudes, reflections, projections, frames, embeddings, direct sums and changes of coordinates, and an adjoint for the metrics of both spaces.
- **Decompositions**: `singular_value_decomposition`, `polar_decomposition`, `pseudoinverse`, `low_rank_approximation`, `condition_number`.
- **Flows**: `OuterDerivation` with `exp`, `rate_of` and `commutator`, and `log`, `fractional_power` and `interpolate` for maps.
- **Classification and invariants**: `is_automorphism`, `is_isometry`, `is_similitude` and 15 more tests, `classify`, `det`, `sign_and_log_determinant`, `adjugate`,
  `volume_factor`, `characteristic_coefficients`, `symmetric_part`, `skew_bivector`, `restrict`.
- **Conversion to similitudes**: `to_similitude` works for one space, and for two spaces with the same metric matrix. `nearest_similitude` gives the closest one.
- **`NuGA.Geometry`**: `affine_map`, `homography`, `pinhole_camera` and `motor_map` for PGA, with `camera_parameters`.
- **`NuGA.Estimation`**: `fit_outermorphism` and `fit_projective_map` find linear maps, affine maps, homographies and cameras from points and lines, with robust losses
  and the uncertainty of the result.
- **`NuGA.Filtering`**: camera measurements of points and lines for the poses of a Kalman filter. **`NuGA.Symmetry`**: `plane_outermorphism` of a Clarke transform.
- A new tutorial script, `examples/11_outermorphisms.jl`, and new chapters of both guides.
- `NuGA.Algebra` still has its own type `Outermorphism` for full multivectors. If you use both modules, write the name of the module before it.

## 0.11.0

This version has the capabilities of NuGApy 0.11.0 and NuGA.NET 0.11.0.

- **Robust updates.** `HuberLoss` and `StudentTLoss` give wrong measurements a small weight, with the keyword `loss` of the filters and of `update!`. `UpdateResult` has the
  field `weights`.
- **Unknown noise.** A `NoiseEstimate` takes the place of a noise covariance, and the filter improves it with each measurement. `fit_noise` finds the noise with the largest
  likelihood for recorded data.
- **Fixed:** with a completely unknown start, a direction that no sensor had shown yet could get a wrong covariance, because of rounding errors.
- **Fixed:** if the noise of a step depends on the state, `smooth` stopped slightly beside the most probable path. This happens for a motion of the other side in
  `predict_motion!`.
- **Changed:** `smooth` has at most 50 iterations instead of 20.

## 0.10.1

This version has the capabilities of NuGApy 0.10.1 and NuGA.NET 0.10.1.

- `NuGA.Calculus`: derivatives of functions of multivectors to any order; derivatives of functions of vectors, bivectors, blades and similitudes; geodesics and parallel
  transport of subspaces; the condition of the exponential and the logarithm; curved surfaces.
- `NuGA.Geometry`: `GeometryCalculus` for points, lines, planes, circles, spheres and motions with rates; `decode_motion`, `encode_motion`, `get_velocity` and the
  velocity fields of rigid motions, similarities and conformal maps.
- `NuGA.Estimation`: fits of flats, circles, spheres, motors, similarities and conformal maps, and a general least-squares solver for versors.
- `NuGA.Filtering`: Kalman filters for vectors, versors, subspaces, poses with inertial sensors, circles and spheres; smoothers, steady states, consistency tests; filters for
  systems with a symmetry, for rotating frames and for polyphase signals; Wiener filters; uncertain ellipses.
- `NuGA.Symmetry`: `ModeDecomposition` for any group, `StateSpaceModel` and `StabilityMargin` for causal passivity and margins, and the groups `phase_permutations` and
  `dual_three_phase`.
- **Results that change.** `reflection` of a PGA flat now gives the reflection in the flat itself, as in NuGApy 0.8.1. Before, it used the metric dual, which is a different
  flat for points and lines.
- Two new tutorials, three new chapters of the API guide, and three of the math guide.

## 0.6.2

First version of NuGA.jl. It has the capabilities of NuGApy 0.6.2 and of the synchronised NuGA.NET, and takes over their version number.

- `NuGA`: Euclidean, Grassmann, canonical, Sylvester and Witt spaces; blades, bivectors, similitudes; converters; factorisation of
  isometries into the smallest number of reflections.
- `NuGA.Geometry`: affine subspaces, PGA, CGA in the canonical and the Witt layout.
- `NuGA.Algebra`, `NuGA.LinAlg`, `NuGA.Symmetry`, `NuGA.Signals`.
- `NuGA.Validations`: 29 suites with references in `BigFloat` arithmetic.
- Math guide, API guide, reference of all public names, and eight tutorial scripts.

Corrected package of 24 December 2026: `src/algebra/algebra.jl` is now `src/algebra/geometric_algebra.jl`. Its old name differed from `Algebra.jl` only in
case, so one of the two files was lost when the archive was extracted on Windows. The code is unchanged.
