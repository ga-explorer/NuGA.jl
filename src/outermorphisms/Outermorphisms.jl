"""
    NuGA.Outermorphisms

Linear maps between two quadratic spaces, extended to blades, bivectors and multivectors (the module `nuga.outermorphisms` of NuGApy,
`NuGA.NET.QuadraticSpaces.Outermorphisms` in C#).

An [`Outermorphism`](@ref) maps every kind of object, and the spaces can have different dimensions and metrics:

```jldoctest
julia> using NuGA, NuGA.Outermorphisms

julia> f = Outermorphism(EuclideanQuadraticSpace(3), EuclideanQuadraticSpace(2), [1 0 2; 0 1 1]);

julia> f([1, 1, 1])
2-element Vector{Float64}:
 3.0
 2.0

julia> round.(singular_value_decomposition(f).singular_values, digits = 8)
2-element Vector{Float64}:
 2.44948974
 1.0
```

A map of a space to itself has more functions, such as [`characteristic_coefficients`](@ref), [`log`](@ref) and [`fractional_power`](@ref).
The logarithm is an [`OuterDerivation`](@ref), the generator of a flow.

`NuGA.Algebra` has another type with the name `Outermorphism`, which works with full multivectors of one algebra. If you use both modules,
write `Outermorphisms.Outermorphism` and `Algebra.Outermorphism`.
"""
module Outermorphisms

using LinearAlgebra
using Random: AbstractRNG, randn
using ..NuGA
using ..NuGA: GeometryError, Space, as_matrix, as_vector, blade_from_image, check_square, column_norms, eye, map_from_canonical,
    map_to_canonical, matrix_exponential
using ..NuGA.Kernels: DeterminantData, determinant_data, log_abs, value
using ..NuGA.Algebra: Algebra, Blade, GeometricAlgebra, Multivector, multivector
using ..NuGA.Calculus: BivectorTangent, SubspaceTangent, VectorTangent, adjugate_and_determinant, from_frame, skew
import ..NuGA: commutator, compose, determinant, direct_sum, generator_matrix, get_inverse, get_invariant_eigenspaces, is_isometry, is_rotation,
    is_similarity, is_zero, map_bivector, map_column_vectors, map_subspace, map_vector
import ..NuGA.Algebra: compound_matrix, from_bivector, from_frames, from_images, from_similitude, to_outermorphism, to_similitude

include("outermorphism.jl")
include("operators.jl")
include("decompositions.jl")
include("derivation.jl")
include("map_operations.jl")
include("exports.jl")

end # module Outermorphisms
