"""
    NuGA.Kernels

Shared numerical kernels: dot products with a fixed order of summation, compensated sums, determinants with a
separate exponent, invariant planes and logarithms of orthogonal matrices, frame alignment, and the factorisation
of isometries into the smallest number of reflections.

Most users do not need this module directly. Its functions work on plain `Float64` vectors and matrices.
"""
module Kernels

using LinearAlgebra
using Random: AbstractRNG, MersenneTwister
import ..GeometryError

include("utils.jl")
include("determinants.jl")
include("accuracy.jl")
include("orthogonal.jl")
include("linalg.jl")
include("reflections.jl")
include("fourier.jl")

end # module Kernels
