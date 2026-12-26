# NuGA.jl

**Numerical geometric algebra for Julia, over real quadratic spaces of any signature.**

NuGA.jl computes with subspaces, bivectors and similitudes of spaces with any symmetric metric: Euclidean, Lorentzian, degenerate, or not diagonal. On top
of these it has projective geometry (PGA), conformal geometry (CGA) in two coordinate layouts, affine subspaces, full multivectors, quaternions and dual
quaternions, and operators on signals with a symmetry. It also has derivatives of functions of all these objects, and Kalman filters for vectors, poses,
subspaces, circles, spheres and polyphase signals.

It is the Julia version of [NuGA.NET](https://github.com/ga-explorer/GeometricAlgebraFulcrumLib) (C#) and [NuGApy](https://github.com/ga-explorer/NuGApy)
(Python) 0.11.0, with the same capabilities and names, and results that agree with both.

- **Factored representations.** A blade is an orthonormal frame with a weight, a similitude is a list of reflections, and a bivector is a skew-symmetric matrix. The
  storage grows with n², so hundreds of dimensions are possible.
- **Any metric.** Null directions and degenerate metrics are ordinary cases.
- **Accurate.** Sums and products in the kernels are compensated, small angles do not cancel, and determinants do not overflow. The package comes
  with [validations](#validations) against `BigFloat` references.
- **Idiomatic Julia.** Multiple dispatch, operators such as `a ∧ b`, `~a`, `f * g`, `f(x)`, `exp(b)` and `log(f)`, and concrete types.
- **No dependencies** outside the standard library.

## Installation

NuGA.jl needs Julia 1.10 or later; all tests pass on 1.10.4 and 1.13.4. From the folder that contains `NuGA.jl`:

```
julia -e 'using Pkg; Pkg.develop(path = "NuGA.jl")'
```

To try it without installing, start `julia --project=NuGA.jl`.

## Quick start

A comment `# → value` states the result of a line. The tests check them.

```julia
using NuGA, LinearAlgebra

# Subspaces of ℝ³ as blades
e3 = EuclideanQuadraticSpace(3)
plane = subspace(e3, [1.0 1; 0 1; 0 0])              # the span of two columns
x = vector(e3, 0, 0, 2)
weight(plane ∧ x)                                    # → 2.0
project_vector(plane, [1.0, 2, 3])                   # → [1, 2, 0]

# Rotations: the right factor acts first
r = rotation(e3, basis_subspace(e3, 2, 3), π / 2) * rotation(e3, basis_subspace(e3, 1, 2), π / 2)
r([1, 0, 0])                                         # → [0, 0, 1]
exp(0.5 * log(r)) * exp(0.5 * log(r)) ≈ r            # → true

# A Lorentz boost in space-time
st = minkowski(4)
boost = exp(0.5 * bivector_from_outer_product(st, [1, 0, 0, 0], [0, 0, 0, 1]))
is_isometry(st, Matrix(boost))                       # → true

# Any symmetric matrix is a metric
s = SylvesterQuadraticSpace([2.0 1 0; 1 -1 0; 0 0 3])
signature(s)                                         # → (2, 1, 0)
```

Conformal and projective geometry:

```julia
using NuGA.Geometry

cga = WittCGaGeometricSpace(3)                       # or CanonicalCGaGeometricSpace(3)
circle = point(cga, [2, 0, 1]) ∧ point(cga, [0, 2, 1]) ∧ point(cga, [-2, 0, 1])
data = decode_opns_blade(cga, translation(cga, [0, 0, 4])(circle))
center(data), real_radius(data)                      # → ([0, 0, 5], 2.0)

pga = PGaGeometricSpace(3)
screw = screw_motion_3d(pga, [0, 0, 0], [0, 0, 1], π / 2, 2.0)
is_same_span(screw(point(pga, [1, 0, 0])), point(pga, [0, 1, 2]))        # → true
```

Multivectors, dual quaternions and symmetry:

```julia
import NuGA: Algebra, LinAlg, Symmetry

ga = euclidean(Algebra.GeometricAlgebra, 3)
a, b = Algebra.vector(ga, 1, 2, 0), Algebra.vector(ga, 0, 1, 3)
string(a * b)                                        # → "2 + 1*e12 + 3*e13 + 6*e23"

turn = LinAlg.from_axis_angle(LinAlg.Quaternion, [0, 0, 1], π / 2)
half = LinAlg.sclerp(one(LinAlg.DualQuaternion), LinAlg.motion([0, 0, 2], turn), 0.5)
LinAlg.transform_points(half, [1, 0, 0])             # → [0.707107, 0.707107, 1]

z = [2.0 0.5 0.4; 0.4 2.0 0.5; 0.5 0.4 2.2]
Symmetry.rho(z, Symmetry.cyclic_channel_shift(3))    # the distance from the balanced operators
```

Derivatives and Kalman filters:

```julia
using NuGA.Calculus, NuGA.Filtering

d = bivector_from_outer_product(e3, [1, 0, 0], [0, 0, 1])
differential(b -> map_vector(exp(b), [1.0, 2, 3]), 0.5 * d, d)       # → [2.153322, 0, -2.315859]

poses = MotorStates(pga)                                             # the state is a motor, its error a bivector
f = KalmanFilter(Gaussian(poses, translation(pga, zeros(3)), covariance_of(poses; linear = 1.0, angular = 0.7)))
marks = [4.0 0 0 -3; 0 5 0 2; 0 0 3 1]                               # known points of the world
update!(f, measured_points(MotorMeasurements(poses), marks, marks .- [1, 0, 0], 0.01)).is_accepted                # → true
```

## Documentation

| | |
|:--|:--|
| [docs/NuGA_API_Guide.md](docs/NuGA_API_Guide.md) | how the package is built and used, part by part, with examples |
| [docs/reference/](docs/reference/) | all public names with their docstrings; `?name` in the REPL shows the same |
| [docs/NuGA_Math_Guide.html](docs/NuGA_Math_Guide.html) | the mathematics and the algorithms (the page loads MathJax from the web for the formulas) |
| [PORTING_NOTES.md](PORTING_NOTES.md) | names and conventions compared with NuGApy and NuGA.NET |
| [examples/](examples/) | tutorial scripts: |

1. [spaces](examples/01_spaces.jl)
2. [blades](examples/02_blades.jl)
3. [bivectors and similitudes](examples/03_bivectors_and_similitudes.jl)
4. [projective geometry](examples/04_projective_geometry.jl)
5. [conformal geometry](examples/05_conformal_geometry.jl)
6. [multivectors and quaternions](examples/06_multivectors.jl)
7. [signals and symmetry](examples/07_signals_and_symmetry.jl)
8. [accuracy, errors and validations](examples/08_accuracy.jl)
9. [derivatives, fits and curved surfaces](examples/09_calculus.jl)
10. [Kalman filters](examples/10_kalman_filters.jl)

## The space families

| Family | Metric | Type |
|:--|:--|:--|
| Euclidean | identity | `EuclideanQuadraticSpace`, `GrassmannSpace` |
| Canonical | `diag(η)`, η ∈ {1, −1, 0} | `CanonicalQuadraticSpace` |
| Sylvester | any symmetric matrix, also singular | `SylvesterQuadraticSpace` |
| Witt | null pairs and a definite rest | `WittQuadraticSpace` |

Each has its blades, bivectors and similitudes, for example `Subspace{WittQuadraticSpace}`, also called `WittSubspace`.

## Tests

```
julia -e 'using Pkg; Pkg.activate("NuGA.jl"); Pkg.test()'
```

or, for some of the files and without downloading anything, from the folder `NuGA.jl`:

```
julia --project=. test/runtests.jl core_fixtures geometry_fixtures
```

The tests compare every part with results of NuGApy for random inputs, and with reference values of NuGA.NET. They run the validations in small dimensions, and
check every result stated in the examples and guides.

## Validations

The validations measure the accuracy of the package against references in `BigFloat` arithmetic and check identities, for random objects in many spaces:

```
julia --project=. bin/validate.jl all --trials 20
julia --project=. bin/validate.jl witt-space --trials 100 --min 2 --max 6
```

From Julia, use `NuGA.Validations.run_validations`. The API guide lists the [names of the suites](docs/NuGA_API_Guide.md#19-validations).

## License

MIT, like NuGApy; see [LICENSE](LICENSE).
