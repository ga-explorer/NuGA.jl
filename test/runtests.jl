# All tests, or some of them by name: julia --project=. test/runtests.jl interface core_fixtures

using LinearAlgebra
using NuGA
using Random
using TOML
using Test

include("fixtures.jl")
include("cases.jl")

const TEST_FILES = [
    "interface",             # text, operators, types, errors
    "special_cases",         # repeated eigenvalues, degenerate metrics, small spaces
    "examples",              # the scripts in examples/ and the code blocks of the documentation
    "csharp_reference",      # results of NuGA.NET
    "core_fixtures",         # results of NuGApy for random inputs
    "algebra_fixtures",
    "linalg_fixtures",
    "signals_fixtures",
    "geometry_fixtures",
    "symmetry_fixtures",
    "calculus",              # derivatives of multivectors, and surfaces
    "calculus_spaces",       # derivatives by vectors, bivectors, blades and similitudes
    "geometry_calculus",     # motions, decoders, and derivatives in PGA and CGA
    "linear_filters",        # covariances, the linear Kalman filter, steady states
    "outermorphisms",        # linear maps between spaces, their decompositions and generators, cameras, and fits of maps
    "forms",                 # bilinear forms
    "integration",           # derivatives of derivatives, integrals, alternating and differential forms
    "map_operations",        # equations, means, observers, time-dependent flows and covariances of maps
    "estimation",            # fitted flats, rounds and transformations
    "state_filters",         # filters for versors, subspaces and nonlinear functions
    "ready_filters",         # filters for motors, extended poses, moving subspaces and round objects
    "robust_filters",        # robust losses, and the estimation of the noise
    "symmetric_filters",     # modes, causal passivity, margins, and the filters for symmetric systems and polyphase signals
    "validations",           # checks against BigFloat references
]

@testset "NuGA" begin
    @testset "$name" for name in (isempty(ARGS) ? TEST_FILES : ARGS)
        # Each file has its own module, because some names mean different things in the parts of the library.
        @eval module $(Symbol("Test_", name))
            using LinearAlgebra, NuGA, Random, TOML, Test
            import ..Main: plain, agree, replay, EXPECTED_ERRORS, run_cases, check, check_result, expects, as_floats, as_matrix, as_vectors, space_of,
                blade_coordinates, numbers
            include($(joinpath(@__DIR__, name * ".jl")))
        end
    end
end
