# Changelog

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
