"""
    NuGA.Estimation

Fits of geometric objects and transformations to data (the module `nuga.estimation` of NuGApy, `NuGA.NET.Estimation` in C#).

- [`fit_flat`](@ref), [`fit_round`](@ref) and [`principal_subspace`](@ref) fit objects to points, with derivatives by the points.
- [`TransformationFit`](@ref) finds the motor, similarity or conformal map between measured objects.
- [`fit_projective_map`](@ref) and [`fit_outermorphism`](@ref) find affine maps, homographies, cameras and linear maps from points and lines.
- [`least_squares`](@ref) is the method behind them, for unknowns that live in a group.
"""
module Estimation

using LinearAlgebra
using ..NuGA
using ..NuGA: Space, eye, thin_qr
using ..NuGA.Calculus
using ..NuGA.Calculus: ScalarJet, SimilitudeTangent, SubspaceTangent, VectorTangent, direction_count, from_frame, scalar_from_rates, value
using ..NuGA.Geometry
using ..NuGA.Geometry: GeometricModel, VelocityField, combined, decode_motion, group_fields, from_null_matrix, null_matrix, similarity_matrix, with_velocity_field
using ..NuGA.Outermorphisms
using ..NuGA.Outermorphisms: map_matrix
using ..NuGA.Filtering
using ..NuGA.Filtering: adjoint_matrix, difference, move_derivative, propagate, read_numbers, read_rates, with_rates

include("least_squares.jl")
include("fitted_objects.jl")
include("transformations.jl")
include("linear_maps.jl")
include("exports.jl")

end # module Estimation
