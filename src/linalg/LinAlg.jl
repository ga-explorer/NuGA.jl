"""
    NuGA.LinAlg

Rotations, reflections and scalings of ℝⁿ stored by their planes and directions, quaternions, and dual quaternions for rigid motions,
points, lines and planes of 3D space (the module `nuga.linalg` of NuGApy, the folder `LinearAlgebra` in C#).

Vectors are arrays of coordinates and the columns of a matrix are a list of vectors.
"""
module LinAlg

using LinearAlgebra
using ..NuGA
using ..NuGA: GeometryError, OrthogonalMatrixDecomposition, RotationPlane, plane_angle, eye, as_vector, thin_qr, unnormalized_sinc
using ..NuGA.Algebra: GeometricAlgebra, Multivector, multivector
# Functions of the core and of the multivectors that get methods here
import ..NuGA: dimensions, get_inverse, slerp
import ..NuGA.Algebra: to_matrix, from_matrix, project, point, from_two_vectors, scalar_product

include("maps.jl")
include("quaternions.jl")
include("dual_quaternions.jl")
include("exports.jl")

end # module LinAlg
