"""
    NuGA.Algebra

Sparse geometric algebra with full multivectors (the module `nuga.algebra` of NuGApy, `NuGA.NET.GeometricAlgebra` in C#).

[`GeometricAlgebra`](@ref) is a metric plus factories, and [`Multivector`](@ref) is the type of its elements:

```jldoctest
julia> using NuGA, NuGA.Algebra

julia> ga = euclidean(GeometricAlgebra, 3);

julia> u, v = vector(ga, 1, 2, 0), vector(ga, 0, 1, 1);

julia> u * v
2 + 1*e12 + 1*e13 + 2*e23
```

The class methods of NuGApy take the type as the first argument here: `Rotor.from_angle(θ, plane)` is
`from_angle(Rotor, θ, plane)`. Basis indices start at 1.
"""
module Algebra

using LinearAlgebra
import LinearAlgebra: givens
using Printf: @sprintf
using Random: AbstractRNG, default_rng
using ..NuGA
using ..NuGA: AbstractQuadraticSpace, Space, GeometryError, Kernels, eye, skew_planes, dot2, as_vector, as_matrix
# Functions of the core that get methods for multivectors, forms and algebras
import Base: cp
import ..NuGA: euclidean, anti_euclidean, semi_euclidean, minkowski, lorentzian, galilean, from_signature, dimensions,
    metric_matrix, tolerances, signature, is_diagonal, is_degenerate, is_euclidean, is_positive_definite, is_minkowski,
    inner_product, norm_squared, distance, distance_squared, is_null_vector, get_metric_weighted_vector, get_metric_gram_matrix,
    get_reciprocal_frame, basis_vector, scalar, vector, bivector, pseudoscalar, outer_product, random_vector, is_zero,
    grade, left_contraction, right_contraction, commutator, get_inverse, scaling_factor, weight, map_vector,
    is_near_zero, determinant, project_vector, contains_vector, is_orthonormal, is_valid, ∧, get_reciprocal_basis,
    to_ga_latex, to_vector, complement

include("form.jl")
include("basis.jl")
include("geometric_algebra.jl")
include("multivector.jl")
include("maps.jl")
include("frames.jl")
include("bivectors.jl")
include("conformal.jl")
include("convert.jl")
include("basis_specs.jl")
include("exports.jl")

end # module Algebra
