"""
    NuGA.Geometry

Euclidean geometry with affine subspaces, projective geometric algebra (PGA) and conformal geometric algebra (CGA): the module
`nuga.geometry` of NuGApy, the folder `Geometry` in C#.

- [`AffineSubspace`](@ref): a point plus a Euclidean subspace.
- [`PGaGeometricSpace`](@ref): the space ℝⁿ in the algebra of signature (n, 0, 1). Hyperplanes are vectors and points are the
  intersection of n hyperplanes. A [`PGaProjectiveMap`](@ref) is an affine map, a homography or a camera.
- [`CanonicalCGaGeometricSpace`](@ref) and [`WittCGaGeometricSpace`](@ref): the space ℝⁿ in the algebra of signature
  (n + 1, 1). They have the same functions and differ only in the coordinates that they use: a diagonal metric with
  `(e₁, …, e_n, e₊, e₋)`, or a metric with the null pair `(e_o, −e_∞, e₁, …, e_n)`.

A flat, sphere, circle or point pair is an ordinary [`Subspace`](@ref) of the space of the model, and a motion or conformal map
is an ordinary [`Similitude`](@ref). So everything in the core works for them, for example `f(blade)` maps a blade.

# CGA in short

The null vectors are `e_o = ½(e₋ − e₊)` (origin) and `e_∞ = e₊ + e₋` (infinity) with `e_o·e_∞ = −1`. A point p is
`p + e_o + ½|p|² e_∞`. A blade X stands for a set of points in one of two encodings: *OPNS* (`p ∧ X = 0`) or *IPNS* (`p ⌋ X = 0`).
There are four kinds of blades (Dorst, Fontijne and Mann, Table 14.1), for a Euclidean attitude E and a centre c:

| kind | OPNS form | `e_∞ ∧ X` | `e_∞ ⌋ X` |
|:-----|:----------|:----------|:----------|
| direction | `E ∧ e_∞` | 0 | 0 |
| flat | `c ∧ E ∧ e_∞` | 0 | not 0 |
| tangent | `c ∧ T_c[E]` | not 0 | not 0, and `X² = 0` |
| round | `(e_o + c + ½(|c|² + ρ²) e_∞) ∧ T_c[E]` | not 0 | not 0 |

The encoders are named `opns_…` and `ipns_…`, and the decoders `decode_opns_…` and `decode_ipns_…`.
"""
module Geometry

using LinearAlgebra
using ..NuGA
using ..NuGA: GeometryError, IdentityMetricSpace, as_vector, check_columns, check_vector, eye, thin_qr
using ..NuGA.LinAlg: Quaternion, DualQuaternion, rotation_part, translation_vector
using ..NuGA.Calculus
using ..NuGA.Algebra: to_subspace
using ..NuGA.Outermorphisms
using ..NuGA.Calculus: Tangent, constant_blade, from_frame, largest, rates_of, relative, scalar_and_rates
import ..NuGA.Calculus: direction_count
import ..NuGA: base_space, compose, dimensions, get_inverse, distance, hodge_dual, is_orthogonal_to, is_same_subspace, project_vector, reflection,
    subspace_dimensions, to_local_coordinates, to_world_coordinates, tolerances
# The same names in the other modules are the same functions, so the modules can be used together.
import ..NuGA.Algebra: center, direction, flat, point, project, squared_radius
import ..NuGA.LinAlg: dual_line, dual_point, translation
import ..NuGA.Outermorphisms: input_space, interpolate, map_matrix, output_space, to_outermorphism

include("affine.jl")
include("models.jl")
include("motions.jl")
include("pga.jl")
include("rounds.jl")
include("cga.jl")
include("cga_versors.jl")
include("components.jl")
include("decoders.jl")
include("motion_models.jl")
include("projective_maps.jl")
include("calculus.jl")
include("exports.jl")
export PGaProjectiveMap, affine_map, camera_parameters, depths, homography, is_affine, linear_part, map_dual_flat, map_flat, map_points, motor_map,
    pinhole_camera, pull_back_dual_flat, pull_back_flat, try_to_motor
export UNDEFINED, DIRECTION, TANGENT, FLAT, ROUND

end # module Geometry
