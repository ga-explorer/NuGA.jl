"""
    NuGA.Symmetry

Linear operators on vector signals that commute with a symmetry group: the module `nuga.symmetry` of NuGApy, the library
`SymmetryOperators` in C#.

Choose a compact group G that acts on the space of signals or phasors. Then four things follow:

- the *operator class*: all real linear operators that commute with G ([`OperatorClass`](@ref), [`commutant_basis`](@ref)),
- the *transform* that splits the space into irreducible pieces of G ([`SequenceTransform`](@ref), [`ClarkeTransform`](@ref),
  [`joint_dft`](@ref), …),
- the *transfer object*: what an operator of the class does on each piece ([`CirculantOperator`](@ref),
  [`ConvolutionOperator`](@ref), …),
- the *distance* of any operator from the class, by averaging over the group ([`rho`](@ref)).

The theorem numbers in the docstrings are those of the C# documentation. [`LADDER_TABLE`](@ref) lists the symmetries and what
belongs to them.

# Conventions

- A signal is a real `T × n` matrix with the samples as rows. A phasor vector u ∈ ℂⁿ is stored in real form as
  `[real(u); imag(u)] ∈ ℝ²ⁿ`, where multiplication by i is the *quarter turn* J.
- The number k of a sequence (0 … n − 1) and the number m of a harmonic (0 … T − 1) keep their mathematical values. The value for k
  is at the index k + 1 of an array.
- All Fourier matrices are unitary (factor `1/√L`), except for amplitudes as in [`phasor`](@ref).
- An operator on signals acts on the vector `vec(x')`: sample after sample.
"""
module Symmetry

using LinearAlgebra
using Random: AbstractRNG, MersenneTwister, default_rng
using ..NuGA
using ..NuGA: GeometryError, eye, fft, ifft
using ..NuGA.Outermorphisms: Outermorphism
import ..NuGA.Outermorphisms: classify, fractional_power, symmetric_part
import ..NuGA.Geometry: linear_part
import ..NuGA.Algebra: dimension, project

include("groups.jl")
include("transforms.jl")
include("dft_rotor.jl")
include("operators.jl")
include("commutant.jl")
include("dihedral.jl")
include("dual_polarization.jl")
include("ladder.jl")
include("passivity.jl")
include("polarization.jl")
include("steered.jl")
include("time_frequency.jl")
include("modes.jl")
include("causal.jl")
include("exports.jl")
export REAL, COMPLEX, QUATERNIONIC

end # module Symmetry
