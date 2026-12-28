"""
    NuGA

Numerical geometric algebra: subspaces, bivectors and similitudes of quadratic spaces with any metric, multivectors, projective
and conformal geometry, linear maps, symmetry transforms and signals. A Julia version of NuGA.NET and NuGApy.

Start with a space, for example [`minkowski`](@ref)`(4)`, and create blades ([`subspace`](@ref)), bivectors
([`bivector`](@ref)) and similitudes ([`rotation`](@ref), [`reflection`](@ref)) in it.
"""
module NuGA

using LinearAlgebra
using Printf: @printf, @sprintf
using Random: Random, AbstractRNG, MersenneTwister, default_rng

include("tolerances.jl")
include("kernels/Kernels.jl")
using .Kernels
for name in names(Kernels; all = true)
    # The kernels are internal, so Kernels exports nothing and every name is taken over here.
    text = string(name)
    (startswith(text, "#") || name in (:Kernels, :eval, :include, :GeometryError)) && continue
    @eval using .Kernels: $name
end

include("spaces/interface.jl")
include("spaces/canonical.jl")
include("spaces/euclidean.jl")
include("spaces/sylvester.jl")
include("spaces/witt.jl")
include("spaces/frames.jl")
include("subspaces/subspace.jl")
include("subspaces/products.jl")
include("subspaces/analysis.jl")
include("subspaces/text.jl")
include("spaces/spectra.jl")
include("bivectors/bivector.jl")
include("bivectors/planes.jl")
include("similitudes/similitude.jl")
include("spaces/factories.jl")
include("converters/converters.jl")

include("exports.jl")

# The parts that build on the core are modules of their own: `using NuGA.Algebra` and so on.
include("algebra/Algebra.jl")
include("linalg/LinAlg.jl")
include("calculus/Calculus.jl")
include("outermorphisms/Outermorphisms.jl")
include("forms/Forms.jl")
include("signals/Signals.jl")
include("geometry/Geometry.jl")
include("symmetry/Symmetry.jl")
include("filtering/Filtering.jl")
include("estimation/Estimation.jl")
include("validations/Validations.jl")

end # module NuGA
