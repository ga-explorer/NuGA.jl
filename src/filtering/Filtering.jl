"""
    NuGA.Filtering

Kalman filters for vectors, versors, subspaces and round objects (the module `nuga.filtering` of NuGApy, `NuGA.NET.Filtering` in C#).

Start with [`LinearKalmanFilter`](@ref) for a linear system.
"""
module Filtering

using LinearAlgebra
using Random: AbstractRNG, MersenneTwister, default_rng, randn
using ..NuGA
using ..NuGA: Space, ifft, thin_qr
using ..NuGA.Calculus
using ..NuGA.Calculus: BivectorTangent, ScalarJet, SimilitudeTangent, SubspaceTangent, VectorTangent, constant_blade, direction_count, euclidean_factor,
    flat_basis, flat_bivector, flat_generator, geodesic_exponential, geodesic_logarithm, parallel_transport, scalar_from_rates, twice_skew, value
using ..NuGA.Geometry
using ..NuGA.Geometry: GeometricModel, PGaGeometricSpace, RigidVelocity, VelocityField, combined, group_fields, with_velocity_field
using ..NuGA.Symmetry
using ..NuGA.Symmetry: modes_of
using ..NuGA.Outermorphisms: Outermorphisms, Outermorphism, map_matrix
import ..NuGA.Calculus: move
import ..NuGA.Symmetry: average, defect
import ..NuGA.Algebra: dimension
import ..NuGA: compose, distance, get_inverse

include("covariance.jl")
include("states.jl")
include("versor_states.jl")
include("subspace_states.jl")
include("gaussian.jl")
include("consistency.jl")
include("robust.jl")
include("noise_estimation.jl")
include("linear.jl")
include("filters.jl")
include("motors.jl")
include("extended_poses.jl")
include("tracking.jl")
include("update_geometry.jl")
include("riccati.jl")
include("symmetric.jl")
include("covariance_symmetry.jl")
include("rotating_frame.jl")
include("spectral.jl")
include("ellipse.jl")
include("polyphase.jl")
include("pose_symmetry.jl")
include("exports.jl")

end # module Filtering
