"""
    NuGA.Calculus

Geometric calculus: derivatives of functions of multivectors, of vectors, bivectors, blades and similitudes of quadratic spaces, and the
geometry of curved surfaces (the module `nuga.calculus` of NuGApy, `NuGA.NET.GeometricCalculus` in C#).

A function written with the functions and operators of multivectors also accepts arguments that carry their derivatives, so the results are
exact up to rounding:

```jldoctest
julia> using NuGA.Algebra, NuGA.Calculus

julia> ga = euclidean(GeometricAlgebra, 3);

julia> x = vector(ga, 1, 2, 2);

julia> gradient(x -> scalar_part(x * x), x)
2*e1 + 4*e2 + 4*e3
```
"""
module Calculus

using LinearAlgebra
using Printf: @sprintf
using ..NuGA
using ..NuGA: AbstractQuadraticSpace, Space, GeometryError, Kernels, eye
using ..NuGA.Algebra
using ..NuGA.Algebra: Algebra, Blade, blade_of, indices_of
using ..NuGA: Bivector, Similitude, Subspace, GrassmannSpace
import Base: cp
import ..NuGA: grade, norm_squared, commutator, get_inverse, ∧, scaling_factor, apply_matrix, base_space, complement, compose, divide_by_magnitude,
    ga_clifford_conjugate, ga_dual, ga_grade_involution, ga_inverse, ga_reverse, ga_undual, get_geodesic_distance, get_invariant_subspaces,
    get_karcher_mean, get_logarithm_bivector, get_principal_angles, hodge_dual, hodge_undual, inner_product, ipns_reflect_in_ipns_subspace,
    ipns_reflect_in_opns_subspace, left_contraction, left_contraction_with_vector, magnitude, magnitude_squared, map_bivector, map_similitude,
    map_subspace, map_using, map_vector, meet, opns_reflect_in_ipns_subspace, opns_reflect_in_opns_subspace, outer_product, project_on_hyperplane,
    project_subspace, project_vector, reflect_in_hyperplane, reflect_in_subspace, reflect_subspace, reflect_vector, reject_subspace, reject_vector,
    right_contraction, right_contraction_with_vector, slerp, squared, subspace_dimensions, symmetric_inner_product, to_vector, vector_left_contraction,
    vector_right_contraction, weight, with_scaling_factor, with_weight
import ..NuGA.Algebra: algebra, scalar_part, even_part, odd_part, grade_involution, clifford_conjugate, dual, undual, edual, eundual, gp, op,
    lcp, rcp, fdp, hip, acp, sp, egp, elcp, ercp, efdp, ehip, ecp, eacp, esp, anti_commutator, enorm, enorm_squared, enormalized,
    versor_inverse, hermitian_inverse, dimension, is_k_vector, span_dimension, project, scalar_product, to_bivector, to_subspace

include("truncation.jl")
include("scalar_jet.jl")
include("multivector_jet.jl")
include("operators.jl")
include("manifolds.jl")
include("quadrature.jl")
include("integration.jl")
include("spaces/matrix_functions.jl")
include("spaces/rates.jl")
include("spaces/tangents.jl")
include("spaces/geodesics.jl")
include("spaces/sensitivity.jl")
include("spaces/operators.jl")
include("exports.jl")

end # module Calculus
