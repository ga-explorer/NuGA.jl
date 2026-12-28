# NuGA.jl

**Numerical geometric algebra for Julia — over real quadratic spaces of *any* signature.**

![Julia 1.10+](https://img.shields.io/badge/julia-1.10%2B-9558B2?logo=julia&logoColor=white)
![No dependencies](https://img.shields.io/badge/dependencies-none-9C27B0)
![License](https://img.shields.io/badge/license-MIT-green)
![Last commit](https://img.shields.io/github/last-commit/ga-explorer/NuGA.jl)
![Repo size](https://img.shields.io/github/repo-size/ga-explorer/NuGA.jl)

NuGA.jl is a Julia library for numerical geometric algebra over real quadratic spaces: Euclidean and
anti-Euclidean, but also Lorentzian, Galilean and fully degenerate metrics. It computes with
**subspaces (blades)**, **bivectors** and **similitudes (scaled versors)** by means of numerical
linear algebra: every blade is a weighted orthonormal frame, every bivector is a skew-symmetric
coefficient matrix, and every transformation is a product of reflections.

On top of the quadratic spaces it has projective geometric algebra (PGA), conformal geometric
algebra (CGA) in two coordinate layouts, and affine subspaces. It also has full multivectors in any
metric, quaternions and dual quaternions, operators that commute with a symmetry group,
vector-valued signals, exact derivatives of functions of all these objects, fits of objects and
motions to data, and square-root Kalman filters.

NuGA.jl is the Julia version of [NuGA.NET](https://github.com/ga-explorer/NuGA.NET) (C#), the
original implementation, and of its Python port [NuGApy](https://github.com/ga-explorer/NuGApy). It
has the same capabilities and names, and its results agree with both.

This is version **0.15.0**. NuGA.jl is one of five libraries with the same capabilities, in C#,
Python, Julia, MATLAB and Rust/TypeScript: see [The NuGA family](#the-nuga-family).

**Contents:** [The NuGA family](#the-nuga-family) · [What's new](#whats-new-in-v0150) · [Why NuGA.jl?](#why-nugajl) · [Space families](#the-space-families) · [Library map](#library-map) · [Installation](#installation) · [Quick start](#quick-start) · [Numerics](#numerics) · [Geometry](#geometry-on-top-pga-cga-and-affine-subspaces) · [Multivectors, symmetry, rigid motions](#full-multivectors-symmetry-operators-and-rigid-motions) · [Calculus and estimation](#geometric-calculus-and-estimation) · [Kalman filters](#kalman-filters) · [Symmetric systems and signals](#symmetric-systems-and-signals) · [Working in Julia](#working-in-julia) · [Conventions](#conventions) · [Tests and validations](#tests-and-validations) · [Documentation](#documentation) · [Repository layout](#repository-layout) · [Background](#background-and-related-work) · [Citation](#citation) · [License](#license)

## The NuGA family

NuGA exists for five programming environments. Choose the repository for your language:

| Library | Language | Role |
|---|---|---|
| [NuGA.NET](https://github.com/ga-explorer/NuGA.NET) | C# (.NET 10) | The original implementation. It also has extended-precision scalars, sample programs, and walkthroughs of the operator theory. |
| [NuGApy](https://github.com/ga-explorer/NuGApy) (`nuga`) | Python (NumPy and SciPy) | The Python port of NuGA.NET, now developed together with it, and the reference for the three versions below. It also has a tutorial notebook. |
| [NuGA.jl](https://github.com/ga-explorer/NuGA.jl) **(this repository)** | Julia (no dependencies) | The Julia version, with multiple dispatch and operators such as `a ∧ b`. |
| [NuGA-MATLAB](https://github.com/ga-explorer/NuGA-MATLAB) (`+nuga`) | MATLAB (no toolboxes) | The MATLAB version, with objects that hold many items at once, and tutorial scripts. |
| [NuGA-Rust](https://github.com/ga-explorer/NuGA-Rust) (`nuga`, `@nuga/core`) | Rust, WebAssembly and TypeScript | The version for native programs, browsers and Node.js, with an interactive website. |

The five libraries have the same version number, the same capabilities and similar names, and the
examples on this page give the same numbers in each of them. NuGA.NET computes a file of reference
values, and NuGApy records test cases for random inputs. The tests of the other libraries read both.

## What's new in v0.15.0

- **Integrals.** `IntegrationDomain` is an oriented curve, surface or solid, from a formula or from a
  mesh of flat pieces. It integrates numbers, multivectors and forms, and `integrate_adaptive` also
  gives an error estimate. `moments` has the mass, the centroid and the inertia. The `cone` of a
  closed surface is the solid inside, so the triangles of a surface are enough. See
  [Integrals and differential forms](#integrals-and-differential-forms).
- **Alternating forms.** `AlternatingForm` holds linear forms and forms of higher degree, with
  the wedge product, the pullback and the Hodge dual. The values and the pullback also work in PGA.
- **Differential forms.** `DifferentialForm` has an exact `exterior_derivative`, the
  Laplacian, the pullback along a map, integrals with the sign of Stokes' theorem, and the
  `potential` of a closed form.
- **Derivatives of derivatives.** The operators of the calculus can be nested, as in
  `curl(y -> curl(f, y), x)`.

Version 0.14.0 introduced [bilinear forms](#bilinear-forms), the solution of equations, means and the
uncertainty of [linear maps](#linear-maps-between-spaces).

## Why NuGA.jl?

- **Arbitrary signature, degeneracy included.** Work in the metric your problem actually lives in:
  Euclidean `R^n`, Minkowski `R^{3,1}`, the degenerate Galilean metric of PGA, or any symmetric,
  possibly singular metric matrix `M`. Null directions and semi-Euclidean signatures are regular
  cases, not error cases.
- **Numerics first.** Every algorithm carries its numerical tolerance. The accuracy-critical kernels
  (dot products, sums, norms, determinants) are compensated, small angles do not cancel, and
  determinants do not overflow.
- **Factored and full representations.** Blades and versors are stored in factored form, so the
  storage grows with `n²` and hundreds of dimensions are possible. When you need sums of different
  grades, there are sparse full multivectors in the same metric and the same coordinates, with
  conversions both ways.
- **Two coordinate layouts for CGA.** Conformal geometry works both in the canonical layout
  (`e_1..e_n, e_+, e_-`) and in the Witt layout (`e_o, -e_inf, e_1..e_n`), with validated
  conversions between them.
- **Derivatives included.** Functions of multivectors, blades, bivectors and similitudes are
  differentiated with exact rules, not with finite differences.
- **Uncertainty included.** The state of a Kalman filter can be a vector, a motor, an extended pose,
  a subspace, a circle or a sphere, with square-root covariances and smoothers.
- **Checked against the other libraries.** The tests compare every part with results of NuGApy for
  random inputs, and with reference values that NuGA.NET computed.
- **Validated, not just tested.** The [validations](#tests-and-validations) measure the accuracy
  against `BigFloat` references, for random objects in many spaces.
- **Idiomatic Julia.** Multiple dispatch, operators such as `a ∧ b`, `~a`, `f * g`, `f(x)`, `exp(b)`
  and `log(f)`, and concrete types.
- **No dependencies** outside the standard library.

## The space families

Five families cover every real quadratic space, each with its space, subspace (blade), bivector and
similitude type:

| Family | Metric | Space type |
|---|---|---|
| Grassmann | identity; the Euclidean engine behind the rest | `GrassmannSpace` |
| Euclidean | identity | `EuclideanQuadraticSpace` |
| Canonical | diagonal η ∈ {−1, 0, +1}ⁿ (degenerate allowed) | `CanonicalQuadraticSpace` |
| Sylvester | general symmetric M = Q·diag(s⊙η)·Qᵀ, also singular | `SylvesterQuadraticSpace` |
| Witt | signature (p, q) as null pairs and a definite tail | `WittQuadraticSpace` |

The Grassmann family is the Euclidean engine behind the rest: every quadratic space has a Grassmann
space of the same dimension and tolerances, and leaves its Euclidean geometry to it. The companion
types are parametric: `Subspace{WittQuadraticSpace}`, also called `WittSubspace`, and in the same
way `WittBivector` and `WittSimilitude`.

## Library map

| Part | Module |
|---|---|
| Spaces, blades, bivectors and similitudes of the five families | `NuGA` |
| Converters between metrics and coordinate layouts | `NuGA` |
| PGA, CGA and affine subspaces | `NuGA.Geometry` |
| Linear maps between two spaces | `NuGA.Outermorphisms` |
| Bilinear forms: inertias, stiffnesses, weights; alternating and differential forms | `NuGA.Forms` |
| Integrals over curves, surfaces, solids and meshes | `NuGA.Calculus` |
| Sparse full multivectors in any metric, rotors, versors, outermorphisms, frames | `NuGA.Algebra` |
| Quaternions, dual quaternions, and linear maps stored by planes and directions | `NuGA.LinAlg` |
| Geometric calculus | `NuGA.Calculus` |
| Fits of objects and motions, least squares for versors | `NuGA.Estimation` |
| Kalman filters, smoothers, steady states, consistency tests | `NuGA.Filtering` |
| Operators that commute with a symmetry group, their transforms, polarization, steered convolutions, passivity and stability | `NuGA.Symmetry` |
| Batched scale-rotations, vector-valued convolution and planar Fourier transforms | `NuGA.Signals` |
| Validations | `NuGA.Validations` |

## Installation

NuGA.jl needs Julia 1.10 or later. All tests of this version pass on 1.13.4.

```bash
git clone https://github.com/ga-explorer/NuGA.jl.git
julia -e 'using Pkg; Pkg.develop(path = "NuGA.jl")'
```

To try it without installing, start `julia --project=NuGA.jl`.

## Quick start

The examples of this page form one program: each one uses the objects of the examples before it. A
comment `# →` states the result of a line.

### Blades, bivectors and rotors

A plane in space and its products, then a Minkowski space, a bivector exponential, and back again:

```julia
using NuGA, LinearAlgebra

e3 = EuclideanQuadraticSpace(3)
plane = subspace(e3, [1.0 1; 0 1; 0 0])                      # the span of two columns
volume = plane ∧ vector(e3, 0, 0, 2)                         # outer product
weight(volume)                                               # → 2
project_vector(plane, [1.0, 2, 3])                           # → [1, 2, 0]

space = minkowski(WittQuadraticSpace, 4)                     # signature (3, 1): one null pair + 2 tail axes
b = 0.2 * bivector_from_outer_product(space, [1, 2, 0.5, -1], [0, 1, 1, 2])
rotor = exp(b)                                               # a similitude (scaled versor)
is_isometry(space, Matrix(rotor))                            # → true
rotor([1, 0, 0, 0])                                          # → [0.9747, -0.4994, -0.4614, -0.8721]
log(rotor) ≈ b                                               # principal logarithm, → true
```

### Conformal geometry

Encode a sphere in the Witt layout, move it, and decode it. The canonical layout has the same
methods:

```julia
using NuGA.Geometry

cga = WittCGaGeometricSpace(3)                               # or CanonicalCGaGeometricSpace(3)
ball = ipns_hyper_sphere(cga, [1, 2, 0], 4.0)                # centre (1, 2, 0), squared radius 4
ipns_round_contains_point(cga, ball, [3, 2, 0])              # → true
moved = translation(cga, [0, 0, 5])(ball)
center(decode_ipns_blade(cga, moved))                        # → [1, 2, 5]
```

## Numerics

- **Tolerances.** `NumericalLinearAlgebraTolerances`, with the short name `Tolerances`, is a set of
  five tolerances: zero, geometric, equivalence, rank and convergence. Every space owns one, and you
  can choose it when you create the space.
- **Compensated kernels.** Dot products and sums carry their rounding errors along (error-free
  transforms), and determinants are stored as a sign and a logarithm.
- **Exponentials and logarithms.** The exponential of a bivector is the matrix exponential of
  `L = C·M`, with structured kernels for diagonal and Witt metrics. The principal logarithm is its
  inverse, in every metric family, degenerate ones included.
- **Few reflections.** The similitude of an isometry matrix has the smallest possible number of
  reflections.
- **`BigFloat` references.** The validations compute their references in `BigFloat` arithmetic. The
  suite `large-dimensions` checks the core pipeline for large n.

## Geometry on top: PGA, CGA, and affine subspaces

- **Affine subspaces**: points, lines, planes and their kin, with distances and containment
  (`AffineSubspace`).
- **PGA** over the Galilean metric (`PGaGeometricSpace`): points, lines and planes, reflections and
  motors. The last basis vector `e_0` is the null direction, with `e_0² = 0`.
- **CGA** in the canonical and the Witt layout (`CanonicalCGaGeometricSpace` and
  `WittCGaGeometricSpace`): encoders for directions, flats, tangents and rounds (OPNS and IPNS),
  classification and decoding, containment and distances, and the full conformal versor set:
  translations, rotations, scalings, inversions, reflections and loxodromic maps.
- **Converters** (the type `SpaceConverter` with `symmetric_to_diagonal`, `symmetric_to_inertia`,
  `symmetric_to_euclidean` and `witt_to_canonical`, and `BilinearSpaceConverter`) turn a computation
  in one metric into a computation in another: symmetric to diagonal, inertia or Euclidean
  coordinates, bilinear spaces, and Witt to canonical coordinates.

### Linear maps between spaces

An outermorphism extends a linear map to blades by `f(a ∧ b) = f(a) ∧ f(b)`. Use it for maps between two
spaces, and for maps that are not similitudes, such as projections and stretches.

```julia
using NuGA.Outermorphisms

spacetime = from_signature(3, 1)
f = Outermorphism(spacetime, e3, [1 0 0 1; 0 2 0 0; 0 0 1 1])
f([1, 2, 3, 4])                                              # → [5, 4, 7]
f(subspace(spacetime, [1.0 0; 0 1; 0 1; 0 0]))               # the image of a plane
rank(f), grade(kernel(f))                                    # → (3, 1)
adjoint(f)                                                   # f(x)·y = x·f̄(y) for the metrics of both spaces
det(hyperplane_reflection(spacetime, [1, 1, 0, 0]))          # → -1
```

A map has the decompositions of its matrix, for the metrics of its spaces, and tests for its kind:

```julia
g = Outermorphism(EuclideanQuadraticSpace(2), [1.2 0.5; 0 0.9])          # the deformation of a sheet
singular_value_decomposition(g).singular_values              # → [1.3709, 0.7878]
det(g)                                                       # → 1.08
parts = polar_decomposition(g)                               # first the stretch, then the isometry
rad2deg(get_primary_rotation_angle(to_similitude(parts.isometry)))       # → 13.3925
is_automorphism(g), is_similitude(g), is_rotation(parts.isometry)        # → (true, false, true)
half = exp(log(g), 0.5)                                      # the state after half of the time
```

For PGA, `affine_map`, `homography` and `pinhole_camera` create maps of points, lines and planes:

```julia
pga, image_space = PGaGeometricSpace(3), PGaGeometricSpace(2)
camera = pinhole_camera(pga, [800 0 320; 0 800 240; 0 0 1])
camera([1, 0.5, 4])                                          # → [520, 340]
image_line = map_flat(camera, line(pga, [1, 0.5, 4], [0, 1, 1]))         # the image of a line
pull_back_flat(camera, image_line)                           # the plane through the camera and the line
```

Maps can be found from measured data. Here a camera is found from the corners and the face centres of a
cube, seen with whole pixels (simulated data). One corner has a wrong match, which the robust loss
almost ignores:

```julia
import NuGA.Estimation, NuGA.Filtering

original = pinhole_camera(pga, [800 0 320; 0 800 240; 0 0 1], nothing, [0.1, -0.2, 6])
faces = Matrix(1.0I, 3, 3)
cube = hcat([Float64[x, y, z] for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)]..., faces, -faces)
pixels = round.(original(cube))
pixels[:, 4] += [40, -25]                                    # a wrong match

found = Estimation.fit_projective_map(pga, image_space; points = cube => pixels, loss = Filtering.StudentTLoss())
round(camera_parameters(found.map).calibration[1, 1], digits = 1)        # → 801.1
round.(camera_parameters(found.map).translation, digits = 3)             # → [0.111, -0.190, 6.004]
round(found.weights[4], digits = 5)                          # → 0.00025
```

- In a space with an indefinite metric, some maps have no singular value decomposition or no polar
  decomposition. These methods then give an error. The metric of PGA is degenerate, so for an affine map
  use its linear part.
- Not every map has a real logarithm: a reflection has none.

### Bilinear forms

A bilinear form is a number `b(x, y)` that is linear in two vectors. Here the masses and the
stiffnesses of a building with three floors are two forms, and their common axes are the modes of its
vibration. The numbers are only an example, in tonnes, MN/m and m, so the energy is in MJ.

```julia
using NuGA.Forms, LinearAlgebra

floors = EuclideanQuadraticSpace(3)
mass = BilinearForm(floors, Diagonal([20.0, 20.0, 15.0]))
stiffness = BilinearForm(floors, [40 -20 0; -20 35 -15; 0 -15 15])
evaluate_quadratic(stiffness, [0.01, 0.02, 0.03]) / 2          # → 0.00275
modes = principal_axes(stiffness, mass)                        # K v = λ M v, with the frequencies in Hz:
sqrt.(1000 * modes.values) / 2π                                # → [2.3746, 6.0992, 8.8023]

# Correlations that were measured one by one do not belong together. The nearest covariance matrix:
measured = BilinearForm(floors, [1 0.9 0.2; 0.9 1 0.9; 0.2 0.9 1])
signature(measured)                                            # → (2, 1, 0)
nearest_positive(measured).matrix[1, :]                        # → [1.0407, 0.8377, 0.2407]
```

- The values of a form do not depend on the metric, so it works in every space, including the one of PGA.
  The principal axes need a positive definite metric or second form.
- A bivector is a skew form. A symmetric form has no blade, which is why it has its own class.

## Full multivectors, symmetry operators, and rigid motions

Multivectors hold only their nonzero terms, in any metric, with rotors, versors, outermorphisms and
frames. The symmetry operators project a matrix on the class that commutes with a group and measure
the distance from it. Quaternions and dual quaternions describe rotations and rigid motions.

```julia
import NuGA: Algebra, LinAlg, Symmetry

ga = euclidean(Algebra.GeometricAlgebra, 3)
string(Algebra.vector(ga, 1, 2, 0) * Algebra.vector(ga, 0, 1, 3))        # → "2 + 1*e12 + 3*e13 + 6*e23"

turn = LinAlg.from_axis_angle(LinAlg.Quaternion, [0, 0, 1], π / 2)
last_pose = LinAlg.motion([0, 0, 2], turn)
half = LinAlg.sclerp(one(LinAlg.DualQuaternion), last_pose, 0.5)         # half of the screw motion
LinAlg.transform_points(half, [1, 0, 0])                                 # → [0.7071, 0.7071, 1]

z = [2.0 0.5 0.4; 0.4 2.0 0.5; 0.5 0.4 2.2]
Symmetry.rho(z, Symmetry.cyclic_channel_shift(3))                        # distance from the balanced operators, → 0.0435
```

## Geometric calculus and estimation

You write a function with the usual methods, and the library differentiates it. The first
derivatives are exact up to rounding, and there is no step size to choose.

| Task | Where |
|---|---|
| Differential, gradient, divergence, curl, Laplacian, adjoint and Jacobian matrix of functions of multivectors, to any order | `NuGA.Calculus`: `gradient`, `differential`, `MultivectorJet`, `ScalarJet` |
| Derivatives of functions of vectors, bivectors, blades and similitudes, in all five families; shortest paths between subspaces and parallel transport | `NuGA.Calculus`: the same functions, `SpaceVector` |
| Curved surfaces: covariant derivatives, shape operator, curvature | `NuGA.Calculus.VectorManifold` |
| Rates of points, lines, planes, circles, spheres and motions in PGA and CGA, and velocities of moving bodies | `NuGA.Geometry`: `GeometryCalculus`, `decode_motion`, `get_velocity` |
| Integrals over curves, surfaces, solids and meshes; alternating and differential forms | `NuGA.Calculus`, `NuGA.Forms` |
| Fits of flats, circles and spheres | `NuGA.Estimation`: `fit_flat`, `fit_round` |
| Fits of motors, similarities and conformal maps | `NuGA.Estimation`: `TransformationFit`, `least_squares` |
| Fits of linear maps, affine maps, homographies and cameras, from points and lines | `NuGA.Estimation`: `fit_projective_map`, `fit_outermorphism` |

```julia
using NuGA.Calculus, NuGA.Estimation

gradient(y -> norm(y), Algebra.vector(ga, 1, 2, 2))                      # x / |x|, → (1/3, 2/3, 2/3)

# The velocity of a rotated point: the derivative by a bivector
spin = bivector_from_outer_product(e3, [1, 0, 0], [0, 0, 1])
differential(b -> map_vector(exp(b), [1.0, 2, 3]), 0.5 * spin, spin)     # → [2.1533, 0, -2.3159]

# The rigid motion that fits measured points best
points = [0.0 1 0 0; 0 0 2 0; 0 0 0 3]                                   # the columns are points
measured = [1.0 1 -1 1; 0 1 0 0; 0 0.01 0 3]
fit = fit_points(TransformationFit(pga, :rigid), points, measured)
decode_motion(pga, fit.transformation).translation                       # → [1.0005, 0.0011, 0.0025]
```

### Integrals and differential forms

An integration domain is an oriented curve, surface or solid. A differential form is a function that
such a domain can integrate: a force along a path, a flux through a surface, or a density in a solid.
The numbers of these examples are not measured.

```julia
using NuGA.Forms

u1, u2, u3 = Algebra.vectors(ga, [1 0 0; 0 1 0; 0 0 1])
# Faraday's law for a ring of 10 cm, in a magnetic field along its axis that falls by 50π T/s
electric = DifferentialForm(ga, 1, [1 => x -> -25π * x[2], 2 => x -> 25π * x[1]])
disk = parametrized_domain((r, p) -> r * (cos(p) * u1 + sin(p) * u2), [(0, 0.1), (0, 2π)]; periodic = [false, true])
integrate(electric, boundary(disk))                            # → 4.9348    # volts, along the ring
integrate(exterior_derivative(electric), disk)                 # → 4.9348    # the same through the disk

# The area that a three-phase voltage sweeps in one period. A drop in phase 2 tilts its plane.
voltage = t -> 325 * (cos(t) * u1 + 0.8 * cos(t - 2π / 3) * u2 + cos(t + 2π / 3) * u3)
period = curve_domain(voltage, 0, 2π; periodic = true)
directed_measure(cone(period, 0 * u1))                         # → "229899*e12 - 287374*e13 + 229899*e23"

# Mass and inertia of a steel body from the triangles of its surface. The points are columns.
surface = mesh_domain(ga, [0 0.3 0 0; 0 0 0.3 0; 0 0 0 0.3], [[1, 3, 2], [1, 2, 4], [1, 4, 3], [2, 3, 4]])
body = moments(cone(surface, 0 * u1), x -> 7850; signed = true)
body.mass                                                      # → 35.325    # kg
inertia_form(EuclideanQuadraticSpace(3), body).matrix[1, :]    # → [0.23844, 0.03974, 0.03974]
```

- A fixed order has no error estimate. Use the adaptive integrals for functions with peaks or corners.
- The test for a closed form looks at some points and is not a proof.
- The number of components grows as 2ⁿ, so the forms are for small dimensions.

## Kalman filters

The filters estimate moving objects from measurements with errors. The uncertainty of a motor is a
covariance of bivectors, so every estimate is again a motor. Covariances are stored as square roots.

| State | Use |
|---|---|
| Vector with linear functions; exact measurements and an unknown start are allowed | `LinearKalmanFilter` |
| Rotation, rigid motion or similarity, from points, directions, lines, planes, spheres or poses | `KalmanFilter` with `MotorStates` |
| Rotation, velocity, position, landmarks and sensor errors of a body with an inertial sensor | `InertialFilter` |
| Subspace that turns | `KalmanFilter` with `SubspaceMotionStates` |
| Circle or sphere | `KalmanFilter` with `RoundStates` |
| Large linear system with a symmetry | `SymmetricKalmanFilter` |
| Sequences, harmonics and frequency of a polyphase signal | `PolyphaseTracker` |
| System that is constant in a turning frame, such as a salient machine | `RotatingFrameFilter` |
| Your own state and functions | `KalmanFilter` |

```julia
using NuGA.Filtering

poses = MotorStates(pga)
start = Gaussian(poses, translation(pga, zeros(3)), covariance_of(poses; linear = 1.0, angular = 0.7))   # deviations
f = KalmanFilter(start)
seen = MotorMeasurements(poses)

marks = [4.0 0 0 -3; 0 5 0 2; 0 0 3 1]                                   # known points of the world
update!(f, measured_points(seen, marks, marks .- [1, 0, 0], 0.01))       # where the body sees them, variance 0.01
turning = [0 -0.3 0; 0.3 0 0; 0 0 0]
predict_velocity!(f, change_of(poses; linear = [0.5, 0, 0], angular = turning), 1.0,
    covariance_of(poses; linear = 0.02, angular = 0.02))
result = update!(f, measured_points(seen, marks[:, 1:1], [2.4, -0.8, 0.0], 0.01); gate = 0.999)           # the gate ignores an outlier
result.is_accepted                                                       # → true
decode_motion(pga, estimate(f).mean).translation                         # → [1.4829, 0.0694, 0.0002]
smooth(f)                                                                # the path, given all measurements
```

`FilterStep` with `steady_state` computes the steady state of a linear filter, and `simulate` tests
whether the errors of a filter have the covariance that it estimates.

### Wrong measurements and unknown noise

New in 0.11.0. Two sensors measure the same constant value 5, and one of the 16 values is wrong. The
robust loss gives it a small weight, and the noise estimate takes the place of a noise covariance
that you do not know:

```julia
values_ = [5.1 4.9; 5.0 5.1; 4.9 5.0; 5.1 9.0; 5.0 4.9; 4.9 5.1; 5.1 5.0; 5.0 4.9]

function run_filter(noise)
    f = LinearKalmanFilter([0.0], unknown_covariance(1))
    for z in eachrow(values_)
        update!(f, z, [1.0; 1.0;;], noise; loss = StudentTLoss(), group_size = 1)     # each sensor has its own weight
    end
    return f
end

noise = NoiseEstimate(2, 1.0; structure = :scale)                        # first guess: variance 1
fit_noise(() -> run_filter(noise), [noise])                              # the most likely noise for recorded data
sqrt(noise_matrix(noise)[1, 1])                                          # → 0.1012
run_filter(noise).mean                                                   # → [5.0029]
```

- With Student's t distribution, the noise is the scale matrix of the errors, not their covariance.
  Huber's loss has only one best state for a linear model.
- A first guess of the noise that is much too small needs many measurements to grow. Start with a
  value that is too large.
- `SymmetricKalmanFilter` and `RotatingFrameFilter` still need a noise that is known.

## Symmetric systems and signals

If a system does not change when its channels change places, its filters, covariances and stability
tests split into small independent parts, the modes of the symmetry group.

| Task | Use |
|---|---|
| Modes of any group, with type and multiplicity | `Symmetry.ModeDecomposition` |
| Filter and steady state with one small problem for each mode | `SymmetricKalmanFilter`, `symmetric_steady_state` |
| Does a covariance have a symmetry? A better estimate from few samples | `symmetry_shares`, `symmetry_test`, `estimate_symmetric_covariance` |
| Axes, plane and direction of an ellipse with errors | `UncertainEllipse` |
| Wiener filters, and the frequency response of a Kalman filter | `wiener_filter`, `SteadyResponse` |
| Passivity and the safe unbalance, without a grid of frequencies | `Symmetry.StateSpaceModel`, `Symmetry.StabilityMargin` |
| Errors of a pose that the symmetry of the markers makes independent | `PoseSymmetry` |
| Best linear part of a function, with its distortion | `best_linear_part` |

Phase a of a three-phase supply falls to 40% at 0.1 s:

```julia
time_ = (0:399) / 2000
volts = [(i == 0 && t >= 0.1 ? 0.4 : 1.0) * cos(2π * (50t - i / 3)) for t in time_, i in 0:2]
tracker = PolyphaseTracker(2000, 50; noise = 0.0025, amplitude_noise = 1.0)
track!(tracker, volts)                                                   # after each sample
amplitudes(smooth(tracker)[301])                                         # zero, negative, positive sequence: → 0.2, 0.2, 0.8

Symmetry.margin(Symmetry.StabilityMargin([-1.0 20; 0 -1]))               # → 0.0499
```

**Vector-valued signals.** `NuGA.Signals` has batched polar scale-rotations
`|x| X^{-1/2} v X^{1/2}`, the vector-valued (VV) convolution of Dalal and Sandoval (direct, or by
FFT for long signals), and planar Fourier transforms.

## Working in Julia

**Operators and calls.** Products, inverses, exponentials and the action of a similitude have short
forms. The right factor of a product acts first:

```julia
r = rotation(e3, basis_subspace(e3, 2, 3), π / 2) * rotation(e3, basis_subspace(e3, 1, 2), π / 2)
r([1, 0, 0])                                                 # → [0, 0, 1]
exp(0.5 * log(r)) * exp(0.5 * log(r)) ≈ r                    # → true

# A Lorentz boost in space-time
st = minkowski(4)
boost = exp(0.5 * bivector_from_outer_product(st, [1, 0, 0, 0], [0, 0, 0, 1]))
is_isometry(st, Matrix(boost))                               # → true

# Any symmetric matrix is a metric
s = SylvesterQuadraticSpace([2.0 1 0; 1 -1 0; 0 0 3])
signature(s)                                                 # → (2, 1, 0)
```

**More geometry.** A circle through three points, moved, and a screw motion in PGA:

```julia
circle = point(cga, [2, 0, 1]) ∧ point(cga, [0, 2, 1]) ∧ point(cga, [-2, 0, 1])
data = decode_opns_blade(cga, translation(cga, [0, 0, 4])(circle))
center(data), real_radius(data)                              # → ([0, 0, 5], 2.0)

screw = screw_motion_3d(pga, [0, 0, 0], [0, 0, 1], π / 2, 2.0)
is_same_span(screw(point(pga, [1, 0, 0])), point(pga, [0, 1, 2]))        # → true
```

**Tutorial scripts** in [examples/](examples/):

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
11. [linear maps, decompositions and cameras](examples/11_outermorphisms.jl)
12. [bilinear forms, equations and means of maps](examples/12_bilinear_forms.jl)
13. [integrals and differential forms](examples/13_integrals_and_forms.jl)

## Conventions

| | NuGA.jl |
|---|---|
| Indices in code | from 1 |
| Basis names in text | from 1: `e12` |
| Vectors | a list of points is a matrix with one point per column, or a vector of vectors |
| Frames of blades, reflection normals | columns of a matrix |
| Signals | T × n: rows are time samples, columns are channels |
| Composition | `f * g` applies `g` first |
| Outer product of blades | `a ∧ b` or `ga_op(a, b)` |

**Sign of quaternions.** The quaternion types store the rotation by θ about the unit axis n as
`(cos θ/2, −sin θ/2 · n)`, the components of the rotor. This is the conjugate of the convention of
most graphics libraries. The geometry functions, such as `euclidean_rotation_from_quaternion_3d`,
read a plain vector `[w, x, y, z]` with `+ sin θ/2 · n`, the common convention, and convert
`Quaternion` objects. The real part of a dual quaternion motion has `+ sin θ/2 · n`, the usual
convention for rigid motions.

## Tests and validations

Run all tests:

```bash
julia -e 'using Pkg; Pkg.activate("NuGA.jl"); Pkg.test()'
```

or, for some of the files and without downloading anything, from the folder `NuGA.jl`:

```bash
julia --project=. test/runtests.jl core_fixtures geometry_fixtures
```

The tests also run the validations in small dimensions, and check every result stated in the
examples and guides.

The validations measure the accuracy of the package against references in `BigFloat` arithmetic and
check identities, for random objects in many spaces:

```bash
julia --project=. bin/validate.jl all --trials 20
julia --project=. bin/validate.jl witt-space --trials 100 --min 2 --max 6
```

From Julia, use `NuGA.Validations.run_validations`. The API guide lists the
[names of the suites](docs/NuGA_API_Guide.md#19-validations).

## Documentation

| Document | Contents |
|---|---|
| Math Guide ([HTML](docs/NuGA_Math_Guide.html), [AsciiDoc](docs/NuGA_Math_Guide.adoc)) | The mathematics and the algorithms (the HTML page loads MathJax from the web for the formulas) |
| [API Guide](docs/NuGA_API_Guide.md) | How the package is built and used, part by part, with examples |
| [Reference](docs/reference/) | All public names with their docstrings; `?name` in the REPL shows the same |
| [Tutorial scripts](examples/) | Thirteen scripts, listed [above](#working-in-julia) |
| [Porting notes](PORTING_NOTES.md) | Names and conventions compared with NuGApy and NuGA.NET |
| [Changelog](CHANGELOG.md) | The changes of each version |

## Repository layout

```text
NuGA.jl/
├─ src/
│  ├─ spaces/  subspaces/  bivectors/  similitudes/     the five families
│  ├─ converters/     converters between metrics and coordinates
│  ├─ geometry/       PGA, CGA (canonical and Witt layouts), affine subspaces
│  ├─ outermorphisms/ linear maps between two spaces
│  ├─ forms/          bilinear, alternating and differential forms
│  ├─ algebra/        sparse full multivectors, rotors, versors, frames
│  ├─ calculus/       derivatives, geodesics, curved surfaces
│  ├─ estimation/     fits of transformations and objects
│  ├─ filtering/      Kalman filters, smoothers, steady states, symmetric systems
│  ├─ symmetry/       operators that commute with a symmetry group
│  ├─ linalg/         quaternions, dual quaternions, linear maps
│  ├─ signals/        vector-valued signals
│  ├─ kernels/        compensated numerical kernels
│  ├─ validations/    accuracy validations with BigFloat references
│  └─ tolerances.jl   NumericalLinearAlgebraTolerances
├─ test/              tests, with reference data in fixtures/
├─ examples/          tutorial scripts
├─ docs/              the guides and the reference of all names
├─ bin/validate.jl    command line of the validations
├─ PORTING_NOTES.md
└─ CHANGELOG.md
```

## Background and related work

The approach is a development of Chapter 5 of Daniel Fontijne's 2007 PhD thesis *Efficient
Implementation of Geometric Algebra*
([pure.uva.nl](https://pure.uva.nl/ws/files/4375498/52687_fontijne.pdf)): the multiplicative,
factorised representation of blades and versors, with `O(n²)` storage and `O(n³)` operations. NuGA
extends it to arbitrary metrics, including degenerate ones, through the isometry group: bivector
exponentials and principal logarithms take the place of versor simplification.

The only other roughly similar implementations are [TbGAL](https://github.com/Prograf-UFF/TbGAL)
(C++) and [GeometricAlgebra.jl](https://github.com/velexi-research/GeometricAlgebra.jl) (Julia,
Euclidean metric only). The NuGApy README
[compares all of them in detail](https://github.com/ga-explorer/NuGApy#comparison-with-related-multiplicative-implementations).

## Citation

If you use NuGA.jl in academic or scientific work, please cite the Zenodo archive of NuGApy,
https://doi.org/10.5281/zenodo.25012349:

> Ahmad Hosny Eid. (2026). *NuGApy: Numerical geometric algebra for Python — over real quadratic spaces of any signature* (v0.15.0). Zenodo. https://doi.org/10.5281/zenodo.25012349

```bibtex
@software{nugapy_25012349,
  author       = {Hosny Eid, Ahmad},
  title        = {NuGApy: Numerical geometric algebra for Python — over real quadratic spaces of any signature},
  year         = {2026},
  publisher    = {Zenodo},
  version      = {v0.15.0},
  doi          = {10.5281/zenodo.25012349},
  url          = {https://doi.org/10.5281/zenodo.25012349}
}
```

## License

Released under the [MIT License](LICENSE). Copyright (c) 2026 Ahmad Hosny Eid.
